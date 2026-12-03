//! R-compatible statistics helpers used by treeWAS.
//!
//! Everything here is a port of an R (4.5) / `scales` (1.4.0) function whose
//! exact floating-point behaviour matters for reproducing treeWAS results:
//!
//! | R | Rust |
//! |---|------|
//! | `quantile(x, probs, type = 7)` | [`quantile7`], [`Sorted::quantile7`] |
//! | `ecdf(x)(q)` | [`Ecdf`] |
//! | `density(x)$x`, `bw.nrd0` | [`density_grid`], [`bw_nrd0`] |
//! | `p.adjust(p, "BH", n)` | [`p_adjust_bh`] |
//! | `p.adjust(p, "BY", n)` | [`p_adjust_by`] |
//! | `chisq.test(x, y, correct = FALSE)$statistic` | [`chisq_statistic`], [`chisq_from_counts`] |
//! | `scales::rescale(x, c(0, 1))` | [`rescale01`] |
//! | `order(x, decreasing = TRUE)` | [`order_decreasing`] |
//! | `colSums` / `sum` (x86 `long double` accumulation) | [`LongDouble`], [`DdSum`], [`Accumulator`], [`SumMode`] |
//!
//! No existing crate offers R's quantile type 7 with its fuzz handling, R's
//! `ecdf` floating-point result (`count / n`), `bw.nrd0`, or an emulation of
//! the x87 80-bit accumulator R uses in `colSums`/`sum`, so these are
//! written by hand (statrs was evaluated and rejected: it has no
//! R-compatible quantile/ecdf and would not change any result here).
//!
//! # `long double` accumulation
//!
//! R's `colSums()`, `rowSums()` and `sum()` accumulate in C `long double`
//! (80-bit x87 extended precision, 64-bit mantissa) on x86-64 and round the
//! result to `double` once.  [`LongDouble`] emulates this bit-exactly
//! (round-to-nearest-even on every addition); [`DdSum`] is a fast
//! double-double accumulator that gives the correctly rounded exact sum
//! (identical to R whenever the 80-bit partial sums are exact, which is
//! always the case for the integer-valued sums of binary phenotypes, and
//! within 1 ulp otherwise).

use crate::error::{Error, Result};
use rayon::prelude::*;

// ---------------------------------------------------------------------------
// accumulators
// ---------------------------------------------------------------------------

/// A running sum of `f64` terms.
pub trait Accumulator: Copy {
    /// The empty sum.
    fn zero() -> Self;
    /// Add one term.  Callers drop `NaN` themselves (`na.rm = TRUE`).
    fn add(&mut self, x: f64);
    /// The sum rounded to `f64`.
    fn value(&self) -> f64;
}

/// Which accumulator to use for the `colSums`-style reductions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SumMode {
    /// Double-double accumulation: correctly rounded sum, fast.  Equal to R
    /// whenever R's 80-bit accumulation is exact (binary phenotypes), else
    /// within 1 ulp of R.
    #[default]
    Fast,
    /// Bit-exact emulation of R's x87 `long double` accumulation (slower).
    R80,
}

/// Double-double (two-double) accumulator: error-free `TwoSum` per term.
#[derive(Clone, Copy, Debug, Default)]
pub struct DdSum {
    hi: f64,
    lo: f64,
}

impl Accumulator for DdSum {
    #[inline]
    fn zero() -> Self {
        DdSum { hi: 0.0, lo: 0.0 }
    }
    #[inline]
    fn add(&mut self, x: f64) {
        let s = self.hi + x;
        let bb = s - self.hi;
        let err = (self.hi - (s - bb)) + (x - bb);
        self.hi = s;
        self.lo += err;
    }
    #[inline]
    fn value(&self) -> f64 {
        if self.hi.is_finite() {
            self.hi + self.lo
        } else {
            self.hi
        }
    }
}

/// Emulation of the x87 80-bit extended-precision accumulator used by R's
/// `colSums`/`sum` (`LDOUBLE`): 64-bit mantissa, round-to-nearest-even after
/// every addition, a single rounding to `f64` at the end.
///
/// Only addition of `f64` terms is supported (all that `colSums`/`sum`
/// need).  Non-finite terms are tracked separately and propagate as in IEEE
/// arithmetic.
#[derive(Clone, Copy, Debug)]
pub struct LongDouble {
    neg: bool,
    /// Normalised (bit 63 set) or 0 for zero.
    mant: u64,
    /// value = mant * 2^exp
    exp: i32,
    nonfinite: f64,
}

impl LongDouble {
    fn from_f64(x: f64) -> LongDouble {
        let bits = x.to_bits();
        let neg = bits >> 63 == 1;
        let e = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        if e == 0 {
            if frac == 0 {
                return LongDouble {
                    neg,
                    mant: 0,
                    exp: 0,
                    nonfinite: 0.0,
                };
            }
            let lz = frac.leading_zeros();
            LongDouble {
                neg,
                mant: frac << lz,
                exp: -1074 - lz as i32,
                nonfinite: 0.0,
            }
        } else {
            LongDouble {
                neg,
                mant: (frac | (1u64 << 52)) << 11,
                exp: e - 1075 - 11,
                nonfinite: 0.0,
            }
        }
    }

    fn add_ld(&mut self, o: LongDouble) {
        if o.mant == 0 {
            return;
        }
        if self.mant == 0 {
            let nf = self.nonfinite;
            *self = o;
            self.nonfinite = nf;
            return;
        }
        let nf = self.nonfinite;
        let (big, small) = if (self.exp, self.mant) >= (o.exp, o.mant) {
            (*self, o)
        } else {
            (o, *self)
        };
        let d = (big.exp - small.exp) as u32;
        let b = (big.mant as u128) << 62;
        let (s, sticky) = if d >= 126 {
            (0u128, true)
        } else {
            let s = (small.mant as u128) << 62;
            let lost = d > 0 && (s & ((1u128 << d) - 1)) != 0;
            (s >> d, lost)
        };
        let r = if big.neg == small.neg {
            b + s
        } else {
            b - s - sticky as u128
        };
        if r == 0 && !sticky {
            *self = LongDouble {
                neg: false,
                mant: 0,
                exp: 0,
                nonfinite: nf,
            };
            return;
        }
        let l = 128 - r.leading_zeros() as i32;
        let mut exp = big.exp - 62;
        let m: u64 = if l > 64 {
            let sh = (l - 64) as u32;
            let low = r & ((1u128 << sh) - 1);
            let mut q = r >> sh;
            let half = 1u128 << (sh - 1);
            if low > half || (low == half && (sticky || (q & 1) == 1)) {
                q += 1;
                if q == 1u128 << 64 {
                    q >>= 1;
                    exp += 1;
                }
            }
            exp += sh as i32;
            q as u64
        } else {
            let sh = (64 - l) as u32;
            exp -= sh as i32;
            (r << sh) as u64
        };
        *self = LongDouble {
            neg: big.neg,
            mant: m,
            exp,
            nonfinite: nf,
        };
    }

    /// Round to `f64` (round-to-nearest-even), as the final `(double)` cast
    /// in R's `colSums`.
    pub fn to_f64(&self) -> f64 {
        if self.nonfinite != 0.0 {
            return self.nonfinite;
        }
        if self.mant == 0 {
            return 0.0;
        }
        let low = self.mant & 0x7ff;
        let mut m53 = self.mant >> 11;
        let mut exp = self.exp + 11;
        if low > 0x400 || (low == 0x400 && (m53 & 1) == 1) {
            m53 += 1;
            if m53 == 1u64 << 53 {
                m53 >>= 1;
                exp += 1;
            }
        }
        let h = exp / 2;
        let v = (m53 as f64) * 2f64.powi(h) * 2f64.powi(exp - h);
        if self.neg { -v } else { v }
    }
}

impl Accumulator for LongDouble {
    #[inline]
    fn zero() -> Self {
        LongDouble {
            neg: false,
            mant: 0,
            exp: 0,
            nonfinite: 0.0,
        }
    }
    #[inline]
    fn add(&mut self, x: f64) {
        if x == 0.0 {
            return;
        }
        if !x.is_finite() {
            self.nonfinite += x;
            return;
        }
        self.add_ld(LongDouble::from_f64(x));
    }
    #[inline]
    fn value(&self) -> f64 {
        self.to_f64()
    }
}

/// `sum(x, na.rm = TRUE)`-style reduction with a chosen accumulator.
pub fn sum_na_rm<A: Accumulator>(xs: impl IntoIterator<Item = f64>) -> f64 {
    let mut a = A::zero();
    for x in xs {
        if !x.is_nan() {
            a.add(x);
        }
    }
    a.value()
}

/// `sum(x, na.rm = TRUE)` (R's x87 accumulation) according to `mode`.
pub fn sum_with(mode: SumMode, xs: impl IntoIterator<Item = f64>) -> f64 {
    match mode {
        SumMode::Fast => sum_na_rm::<DdSum>(xs),
        SumMode::R80 => sum_na_rm::<LongDouble>(xs),
    }
}

// ---------------------------------------------------------------------------
// sorting helpers
// ---------------------------------------------------------------------------

/// `order(x, decreasing = TRUE)` (0-based result): R's default radix method
/// is stable, so ties keep their original order; `NaN`s go last.
pub fn order_decreasing(x: &[f64]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|&a, &b| match (x[a].is_nan(), x[b].is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Greater,
        (false, true) => std::cmp::Ordering::Less,
        (false, false) => x[b].partial_cmp(&x[a]).unwrap_or(std::cmp::Ordering::Equal),
    });
    idx
}

/// A sorted (ascending) copy of a `NaN`-free vector, for repeated quantile
/// queries.
#[derive(Clone, Debug)]
pub struct Sorted {
    v: Vec<f64>,
}

impl Sorted {
    /// Sort `x`.  Like R's `quantile(na.rm = FALSE)` this is an error if
    /// `x` contains `NaN`.
    pub fn new(x: &[f64]) -> Result<Sorted> {
        if x.iter().any(|v| v.is_nan()) {
            return Err(Error::InvalidData(
                "missing values and NaN's not allowed in quantile()".into(),
            ));
        }
        let mut v = x.to_vec();
        if v.len() > 50_000 {
            v.par_sort_unstable_by(|a, b| a.total_cmp(b));
        } else {
            v.sort_unstable_by(|a, b| a.total_cmp(b));
        }
        Ok(Sorted { v })
    }

    /// The sorted values.
    pub fn as_slice(&self) -> &[f64] {
        &self.v
    }

    /// `quantile(x, probs = p, type = 7)` for a single probability.
    ///
    /// Port of `stats::quantile.default` (type 7, `fuzz = 0`):
    /// `index = 1 + (n-1)p`, `lo = floor(index)`, `hi = ceiling(index)`,
    /// `qs = x[lo]`, and if `index > lo` and `x[hi] != x[lo]`:
    /// `qs = (1-h) x[lo] + h x[hi]` with `h = index - lo`.
    /// `p` is clamped to `[0, 1]`; `p` outside `[-100 eps, 1 + 100 eps]` is an error as in R.
    pub fn quantile7(&self, p: f64) -> Result<f64> {
        let eps = 100.0 * f64::EPSILON;
        if p.is_nan() {
            return Ok(f64::NAN);
        }
        if p < -eps || p > 1.0 + eps {
            return Err(Error::InvalidArgument("'probs' outside [0,1]".into()));
        }
        let p = p.clamp(0.0, 1.0);
        let n = self.v.len();
        if n == 0 {
            return Ok(f64::NAN);
        }
        let index = 1.0 + ((n - 1) as f64) * p;
        let lo = index.floor();
        let hi = index.ceil();
        let qs = self.v[lo as usize - 1];
        let xh = self.v[hi as usize - 1];
        if index > lo && xh != qs {
            let h = index - lo;
            Ok((1.0 - h) * qs + h * xh)
        } else {
            Ok(qs)
        }
    }
}

/// `unname(quantile(x, probs, type = 7))` (no `NA`s allowed in `x`).
pub fn quantile7(x: &[f64], probs: &[f64]) -> Result<Vec<f64>> {
    let s = Sorted::new(x)?;
    probs.iter().map(|&p| s.quantile7(p)).collect()
}

// ---------------------------------------------------------------------------
// ecdf
// ---------------------------------------------------------------------------

/// `ecdf(x)`: the empirical CDF of the non-missing values of `x`.
///
/// Evaluates to `#{x_i <= q} / n` (right-continuous step function), which is
/// exactly R's `cumsum(tabulate(match(x, vals)))/n` at the step values.
/// `NaN` values of `x` are dropped by `sort()` in R; `n` counts only the
/// non-`NaN` values.  Evaluating at `NaN` gives `NaN`.
#[derive(Clone, Debug)]
pub struct Ecdf {
    v: Vec<f64>,
    n: f64,
}

impl Ecdf {
    /// Build the ECDF (R: error "'x' must have 1 or more non-missing values"
    /// if empty).
    pub fn new(x: &[f64]) -> Result<Ecdf> {
        let mut v: Vec<f64> = x.iter().copied().filter(|a| !a.is_nan()).collect();
        if v.is_empty() {
            return Err(Error::InvalidArgument(
                "'x' must have 1 or more non-missing values".into(),
            ));
        }
        if v.len() > 50_000 {
            v.par_sort_unstable_by(|a, b| a.total_cmp(b));
        } else {
            v.sort_unstable_by(|a, b| a.total_cmp(b));
        }
        let n = v.len() as f64;
        Ok(Ecdf { v, n })
    }

    /// Build from an already sorted `NaN`-free sample (no re-sorting).
    pub fn from_sorted(s: Sorted) -> Result<Ecdf> {
        if s.v.is_empty() {
            return Err(Error::InvalidArgument(
                "'x' must have 1 or more non-missing values".into(),
            ));
        }
        let n = s.v.len() as f64;
        Ok(Ecdf { v: s.v, n })
    }

    /// Number of non-missing observations.
    pub fn n(&self) -> usize {
        self.v.len()
    }

    /// `ecdf(x)(q)`.
    #[inline]
    pub fn eval(&self, q: f64) -> f64 {
        if q.is_nan() {
            return f64::NAN;
        }
        // total_cmp orders -0 < +0; R treats them as equal: compare numerically.
        let cnt = self.v.partition_point(|&a| a <= q);
        cnt as f64 / self.n
    }

    /// `ecdf(x)(x_i)` for every sample point, in ascending sample order
    /// (`#{x <= x_i} / n`; tied points share the value of the last tie).
    pub fn at_sample_points(&self) -> Vec<f64> {
        let nn = self.v.len();
        let mut out = vec![0.0; nn];
        // walk groups of ties from the top
        let mut i = nn;
        while i > 0 {
            let mut j = i;
            while j > 0 && self.v[j - 1] == self.v[i - 1] {
                j -= 1;
            }
            let val = i as f64 / self.n;
            for o in &mut out[j..i] {
                *o = val;
            }
            i = j;
        }
        out
    }

    /// Number of observations `>= q` (`n` for `q = -inf`, `0` for `NaN`).
    #[inline]
    pub fn count_ge(&self, q: f64) -> usize {
        if q.is_nan() {
            return 0;
        }
        self.v.len() - self.v.partition_point(|&a| a < q)
    }

    /// Largest observation.
    pub fn max(&self) -> f64 {
        self.v.last().copied().unwrap_or(f64::NAN)
    }

    /// `1 - ecdf(x)(q)` for every element of `q` (parallel).
    pub fn one_minus_eval(&self, q: &[f64]) -> Vec<f64> {
        q.par_iter().map(|&a| 1.0 - self.eval(a)).collect()
    }
}

// ---------------------------------------------------------------------------
// density grid
// ---------------------------------------------------------------------------

/// `sd(x)` (two-pass, accumulated in double-double).
pub fn sd(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 2 {
        return f64::NAN;
    }
    let mut s = DdSum::zero();
    for &v in x {
        s.add(v);
    }
    let mean = s.value() / n as f64;
    let mut ss = DdSum::zero();
    for &v in x {
        let d = v - mean;
        ss.add(d * d);
    }
    (ss.value() / (n - 1) as f64).sqrt()
}

/// `bw.nrd0(x)`: Silverman's rule of thumb, `0.9 * min(sd, IQR/1.34) * n^-0.2`.
pub fn bw_nrd0(x: &[f64]) -> Result<f64> {
    if x.len() < 2 {
        return Err(Error::InvalidArgument("need at least 2 data points".into()));
    }
    let hi = sd(x);
    let s = Sorted::new(x)?;
    let iqr = s.quantile7(0.75)? - s.quantile7(0.25)?;
    let mut lo = hi.min(iqr / 1.34);
    if lo == 0.0 {
        lo = hi;
        if lo == 0.0 {
            lo = x[0].abs();
            if lo == 0.0 {
                lo = 1.0;
            }
        }
    }
    Ok(0.9 * lo * (x.len() as f64).powf(-0.2))
}

/// The evaluation grid of `density(x)` with defaults (gaussian kernel,
/// `bw = "nrd0"`, `n = 512`, `cut = 3`).
#[derive(Clone, Debug)]
pub struct DensityGrid {
    /// Bandwidth (`density(x)$bw`).
    pub bw: f64,
    /// Grid points (`density(x)$x`), `from = min - 3 bw` to `to = max + 3 bw`.
    pub x: Vec<f64>,
}

/// `density(x)$x` and `$bw`.
///
/// treeWAS only ever uses `quantile(density(abs(corr.sim))$x, p)`, which
/// depends on the grid alone (range and `bw`); the density estimate `y`
/// itself (binning + FFT + `approx`) is **not** computed.
pub fn density_grid(x: &[f64]) -> Result<DensityGrid> {
    if x.iter().any(|v| v.is_nan()) {
        return Err(Error::InvalidData("'x' contains missing values".into()));
    }
    let finite: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.len() < 2 {
        return Err(Error::InvalidArgument(
            "need at least 2 points to select a bandwidth automatically".into(),
        ));
    }
    let bw = bw_nrd0(&finite)?;
    if !bw.is_finite() {
        return Err(Error::InvalidData("non-finite 'bw'".into()));
    }
    if bw <= 0.0 {
        return Err(Error::InvalidData("'bw' is not positive.".into()));
    }
    let mn = finite.iter().copied().fold(f64::INFINITY, f64::min);
    let mx = finite.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let from = mn - 3.0 * bw;
    let to = mx + 3.0 * bw;
    let n = 512usize;
    // seq.int(from, to, length.out = n): from + i * by, endpoints exact.
    let by = (to - from) / (n - 1) as f64;
    let mut g = Vec::with_capacity(n);
    for i in 0..n {
        g.push(if i == 0 {
            from
        } else if i == n - 1 {
            to
        } else {
            from + i as f64 * by
        });
    }
    Ok(DensityGrid { bw, x: g })
}

// ---------------------------------------------------------------------------
// p.adjust
// ---------------------------------------------------------------------------

/// Harmonic number `H_n = sum_{k=1..=n} 1/k` (the Benjamini–Yekutieli factor
/// `c(n)`), accumulated in double-double precision.
pub fn harmonic_number(n: usize) -> f64 {
    let mut acc = DdSum::zero();
    for k in 1..=n {
        acc.add(1.0 / k as f64);
    }
    acc.value()
}

fn p_adjust_step_up(p: &[f64], n: usize, scale: Option<f64>) -> Result<Vec<f64>> {
    let has_nan = p.iter().any(|v| v.is_nan());
    if !has_nan {
        let lp = p.len();
        if n < lp {
            return Err(Error::InvalidArgument(
                "p.adjust: n must be >= length(p)".into(),
            ));
        }
        if n <= 1 {
            return Ok(p.to_vec());
        }
        // Inputs are usually already sorted decreasing (treeWAS sorts them first):
        // `order()` is then the identity (stable ties) and the sort can be skipped.
        let o: Vec<usize> = if p.windows(2).all(|w| w[0] >= w[1]) {
            (0..lp).collect()
        } else {
            order_decreasing(p)
        };
        let num = match scale {
            Some(q) => q * n as f64,
            None => n as f64,
        };
        let mut out = vec![0.0; lp];
        let mut cm = f64::INFINITY;
        for (k, &oi) in o.iter().enumerate() {
            let i = (lp - k) as f64;
            let v = (num / i) * p[oi];
            cm = if v < cm || v.is_nan() { v } else { cm };
            out[oi] = cm.min(1.0);
        }
        return Ok(out);
    }

    let valid: Vec<usize> = (0..p.len()).filter(|&i| !p[i].is_nan()).collect();
    let lp = valid.len();
    if n < lp {
        return Err(Error::InvalidArgument(
            "p.adjust: n must be >= number of non-NaN p-values".into(),
        ));
    }
    if n <= 1 {
        return Ok(p.to_vec());
    }
    let vp: Vec<f64> = valid.iter().map(|&i| p[i]).collect();
    let o: Vec<usize> = if vp.windows(2).all(|w| w[0] >= w[1]) {
        (0..lp).collect()
    } else {
        order_decreasing(&vp)
    };
    let num = match scale {
        Some(q) => q * n as f64,
        None => n as f64,
    };
    let mut out = vec![f64::NAN; p.len()];
    let mut cm = f64::INFINITY;
    for (k, &oi) in o.iter().enumerate() {
        let i = (lp - k) as f64;
        let v = (num / i) * vp[oi];
        cm = if v < cm || v.is_nan() { v } else { cm };
        out[valid[oi]] = cm.min(1.0);
    }
    Ok(out)
}

/// `p.adjust(p, method = "fdr" | "BH", n = n)`.
///
/// `NaN` entries are preserved as `NaN` and excluded from the rank vector
/// (like R's `p.adjust`, where `lp = sum(!is.na(p))` and `n >= lp` is
/// required):
/// `i <- lp:1; o <- order(p, decreasing = TRUE); ro <- order(o);
/// pmin(1, cummin(n/i * p[o]))[ro]`.  For `n <= 1` the input is returned
/// unchanged, as in R.
pub fn p_adjust_bh(p: &[f64], n: usize) -> Result<Vec<f64>> {
    p_adjust_step_up(p, n, None)
}

/// `p.adjust(p, method = "BY", n = n)` (Benjamini & Yekutieli 2001).
///
/// Same step-up adjustment as [`p_adjust_bh`] multiplied by the harmonic
/// factor `c(n) = sum_{k=1..=n} 1/k`:
/// `q <- sum(1/(1:n)); pmin(1, cummin(q * n / i * p[o]))[ro]`.
/// `NaN` entries stay `NaN` and are excluded from `lp`; requires `n >= lp`,
/// and returns `p` unchanged for `n <= 1`, as in R.
pub fn p_adjust_by(p: &[f64], n: usize) -> Result<Vec<f64>> {
    let q = if n <= 1 { 1.0 } else { harmonic_number(n) };
    p_adjust_step_up(p, n, Some(q))
}

// ---------------------------------------------------------------------------
// rescale
// ---------------------------------------------------------------------------

/// `scales::rescale(x, to = c(0, 1))` (scales 1.4.0).
///
/// `from = range(x, na.rm = TRUE, finite = TRUE)`; if `from` is a zero range
/// (`scales::zero_range`, tolerance `1000 eps`) every non-missing value
/// becomes `0.5` (`mean(to)`), otherwise `(x - min) / (max - min)`.
/// Missing values stay `NaN`.  If there is no finite value the input is
/// returned unchanged.
pub fn rescale01(x: &[f64]) -> Vec<f64> {
    let mut mn = f64::INFINITY;
    let mut mx = f64::NEG_INFINITY;
    for &v in x {
        if v.is_finite() {
            mn = mn.min(v);
            mx = mx.max(v);
        }
    }
    if mn > mx {
        return x.to_vec();
    }
    if zero_range(mn, mx) {
        return x
            .iter()
            .map(|&v| if v.is_nan() { f64::NAN } else { 0.5 })
            .collect();
    }
    let d = mx - mn;
    x.iter().map(|&v| (v - mn) / d * 1.0 + 0.0).collect()
}

/// `scales::zero_range(c(a, b))` for finite `a <= b`.
pub fn zero_range(a: f64, b: f64) -> bool {
    if a == b {
        return true;
    }
    if a.is_infinite() || b.is_infinite() {
        return false;
    }
    let m = a.abs().min(b.abs());
    if m == 0.0 {
        return false;
    }
    ((a - b) / m).abs() < 1000.0 * f64::EPSILON
}

// ---------------------------------------------------------------------------
// chi-square statistic
// ---------------------------------------------------------------------------

/// Pearson's chi-square statistic of a contingency table (column-major
/// `nrow x ncol` counts), as `chisq.test(correct = FALSE)$statistic`.
///
/// Empty rows/columns are dropped first (R builds the table from
/// `factor(x[OK])`, which drops unused levels).  Returns `None` if fewer
/// than two rows or two columns remain, where R stops with
/// `'x' and 'y' must have at least 2 levels`.
///
/// `E = outer(rowSums, colSums) / n` and `sum((abs(O - E) - 0)^2 / E)`
/// accumulated column-major with `acc`.
pub fn chisq_from_counts_with<A: Accumulator>(
    counts: &[u32],
    nrow: usize,
    ncol: usize,
) -> Option<f64> {
    debug_assert_eq!(counts.len(), nrow * ncol);
    // Small fixed-size fast path avoids allocation for up to 32 levels.
    const MAXK: usize = 32;
    let mut rs_buf = [0u64; MAXK];
    let mut cs_buf = [0u64; MAXK];
    let (mut rs_vec, mut cs_vec);
    let (rs, cs): (&mut [u64], &mut [u64]) = if nrow <= MAXK && ncol <= MAXK {
        (&mut rs_buf[..nrow], &mut cs_buf[..ncol])
    } else {
        rs_vec = vec![0u64; nrow];
        cs_vec = vec![0u64; ncol];
        (&mut rs_vec[..], &mut cs_vec[..])
    };
    let mut n = 0u64;
    for j in 0..ncol {
        for i in 0..nrow {
            let c = counts[j * nrow + i] as u64;
            rs[i] += c;
            cs[j] += c;
            n += c;
        }
    }
    let nr = rs.iter().filter(|&&r| r > 0).count();
    let nc = cs.iter().filter(|&&c| c > 0).count();
    if nr < 2 || nc < 2 {
        return None;
    }
    let nf = n as f64;
    let mut acc = A::zero();
    for j in 0..ncol {
        if cs[j] == 0 {
            continue;
        }
        for i in 0..nrow {
            if rs[i] == 0 {
                continue;
            }
            let e = (rs[i] as f64 * cs[j] as f64) / nf;
            let d = (counts[j * nrow + i] as f64 - e).abs();
            acc.add(d * d / e);
        }
    }
    Some(acc.value())
}

/// [`chisq_from_counts_with`] using the accumulator selected by `mode`.
pub fn chisq_from_counts(mode: SumMode, counts: &[u32], nrow: usize, ncol: usize) -> Option<f64> {
    match mode {
        SumMode::Fast => chisq_from_counts_with::<DdSum>(counts, nrow, ncol),
        SumMode::R80 => chisq_from_counts_with::<LongDouble>(counts, nrow, ncol),
    }
}

/// `chisq.test(x, y, correct = FALSE)$statistic` for two numeric vectors
/// (`NaN` = `NA`).  Pairs with a missing element are dropped; both vectors
/// are treated as factors with levels in increasing numeric order.
///
/// Returns `Ok(None)` when R would raise
/// `'x' and 'y' must have at least 2 levels`.
pub fn chisq_statistic(mode: SumMode, x: &[f64], y: &[f64]) -> Result<Option<f64>> {
    if x.len() != y.len() {
        return Err(Error::InvalidArgument(
            "'x' and 'y' must have the same length".into(),
        ));
    }
    let keep: Vec<usize> = (0..x.len())
        .filter(|&i| !x[i].is_nan() && !y[i].is_nan())
        .collect();
    let levels = |v: &[f64]| -> Vec<f64> {
        let mut l: Vec<f64> = keep.iter().map(|&i| v[i]).collect();
        l.sort_unstable_by(|a, b| a.total_cmp(b));
        l.dedup_by(|a, b| a == b);
        l
    };
    let lx = levels(x);
    let ly = levels(y);
    let mut counts = vec![0u32; lx.len() * ly.len()];
    for &i in &keep {
        let a = lx.partition_point(|&l| l < x[i]);
        let b = ly.partition_point(|&l| l < y[i]);
        counts[b * lx.len() + a] += 1;
    }
    Ok(chisq_from_counts(mode, &counts, lx.len(), ly.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_double_basics() {
        let mut a = LongDouble::zero();
        for _ in 0..10 {
            a.add(0.1);
        }
        // 80-bit accumulation of ten 0.1: rounds to exactly 1.0 as in C long double
        assert_eq!(a.value(), 1.0);
        let mut b = LongDouble::zero();
        b.add(1e16);
        b.add(1.0);
        b.add(-1e16);
        assert_eq!(b.value(), 1.0); // 64-bit mantissa keeps the 1
        let mut c = LongDouble::zero();
        c.add(1.0);
        c.add(-1.0);
        assert_eq!(c.value(), 0.0);
        let mut d = LongDouble::zero();
        d.add(-3.5);
        d.add(1.25);
        assert_eq!(d.value(), -2.25);
    }

    #[test]
    fn quantile_simple() {
        let q = quantile7(&[1.0, 2.0, 3.0, 4.0], &[0.0, 0.5, 1.0]).unwrap();
        assert_eq!(q, vec![1.0, 2.5, 4.0]);
        assert!(quantile7(&[1.0, f64::NAN], &[0.5]).is_err());
    }

    #[test]
    fn rescale_zero_range() {
        assert_eq!(rescale01(&[2.0, 2.0, f64::NAN])[..2], [0.5, 0.5]);
        assert_eq!(rescale01(&[1.0, 2.0, 3.0]), vec![0.0, 0.5, 1.0]);
    }

    fn assert_close(got: &[f64], want: &[f64], tol: f64) {
        assert_eq!(got.len(), want.len());
        for (k, (&g, &w)) in got.iter().zip(want).enumerate() {
            if w.is_nan() {
                assert!(g.is_nan(), "idx {k}: expected NaN, got {g}");
            } else {
                assert!(
                    (g - w).abs() <= tol,
                    "idx {k}: got {g:.17e}, want {w:.17e} (diff {:e})",
                    (g - w).abs()
                );
            }
        }
    }

    #[test]
    fn p_adjust_bh_and_by_match_r_and_statsmodels() {
        // Basic ascending input (n = 5); verified against R's p.adjust and statsmodels multipletests
        let p = [0.001, 0.004, 0.01, 0.02, 0.5];
        assert_close(
            &p_adjust_bh(&p, 5).unwrap(),
            &[0.005, 0.01, 0.016666666666666666, 0.025, 0.5],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p, 5).unwrap(),
            &[
                0.011416666666666667,
                0.022833333333333334,
                0.03805555555555556,
                0.05708333333333333,
                1.0,
            ],
            1e-15,
        );

        // Unsorted with ties
        let p2 = [0.2, 0.01, 0.8, 0.01, 0.05];
        assert_close(
            &p_adjust_bh(&p2, 5).unwrap(),
            &[0.25, 0.025, 0.8, 0.025, 0.08333333333333334],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p2, 5).unwrap(),
            &[
                0.5708333333333333,
                0.05708333333333333,
                1.0,
                0.05708333333333333,
                0.19027777777777777,
            ],
            1e-15,
        );

        // n > lp (e.g. n_tests = 3)
        assert_close(
            &p_adjust_bh(&p, 15).unwrap(),
            &[0.015, 0.03, 0.05, 0.075, 1.0],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p, 15).unwrap(),
            &[
                0.0497734348984349,
                0.0995468697968698,
                0.16591144966144966,
                0.2488671744921745,
                1.0,
            ],
            1e-15,
        );

        // Reverse cummin step-up monotonicity with ties
        let p3 = [0.0005, 0.001, 0.001, 0.04, 0.05, 0.99];
        assert_close(
            &p_adjust_bh(&p3, 6).unwrap(),
            &[0.002, 0.002, 0.002, 0.06, 0.06, 0.99],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p3, 6).unwrap(),
            &[
                0.004900000000000001,
                0.004900000000000001,
                0.004900000000000001,
                0.14700000000000002,
                0.14700000000000002,
                1.0,
            ],
            1e-15,
        );

        // NaNs excluded from lp and preserved at their positions
        let p_nan = [0.001, f64::NAN, 0.01, 0.02, f64::NAN, 0.5];
        assert_close(
            &p_adjust_bh(&p_nan, 4).unwrap(),
            &[0.004, f64::NAN, 0.02, 0.026666666666666665, f64::NAN, 0.5],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p_nan, 4).unwrap(),
            &[
                0.008333333333333335,
                f64::NAN,
                0.04166666666666667,
                0.055555555555555566,
                f64::NAN,
                1.0,
            ],
            1e-15,
        );
        assert_close(
            &p_adjust_bh(&p_nan, 12).unwrap(),
            &[0.012, f64::NAN, 0.06, 0.08, f64::NAN, 1.0],
            1e-15,
        );
        assert_close(
            &p_adjust_by(&p_nan, 12).unwrap(),
            &[
                0.03723852813852814,
                f64::NAN,
                0.1861926406926407,
                0.24825685425685426,
                f64::NAN,
                1.0,
            ],
            1e-15,
        );

        // Edge cases: n <= 1, empty, all-NaN, n < lp error
        assert_eq!(p_adjust_bh(&[0.05], 1).unwrap(), vec![0.05]);
        assert_eq!(p_adjust_by(&[0.05], 1).unwrap(), vec![0.05]);
        assert_eq!(p_adjust_bh(&[], 0).unwrap(), Vec::<f64>::new());
        assert_eq!(p_adjust_by(&[], 0).unwrap(), Vec::<f64>::new());
        let all_nan = p_adjust_bh(&[f64::NAN, f64::NAN], 0).unwrap();
        assert!(all_nan.iter().all(|v| v.is_nan()));
        assert!(p_adjust_bh(&p, 4).is_err());
        assert!(p_adjust_by(&p, 4).is_err());
        assert!(p_adjust_bh(&p_nan, 3).is_err());
        assert!(p_adjust_by(&p_nan, 3).is_err());

        // Harmonic number sanity check
        assert_eq!(harmonic_number(0), 0.0);
        assert_eq!(harmonic_number(1), 1.0);
        assert!((harmonic_number(4) - (1.0 + 0.5 + 1.0 / 3.0 + 0.25)).abs() < 1e-15);
    }
}
