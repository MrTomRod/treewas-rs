//! Bit-exact reimplementation of R's random number generation.
//!
//! Reproduces R >= 3.6 defaults:
//! `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` — `set.seed()`,
//! `runif`, `sample()` / `sample.int()` (uniform and weighted, with and
//! without replacement), `rnorm`-style `norm_rand`, `exp_rand` and `rpois`.
//!
//! # What is a crate and what is custom
//!
//! The Mersenne-Twister core (state refill and output) comes from the
//! [`rand_mt`] crate.  Everything that makes R's stream what it is is
//! ported by hand from the R 4.5.2 sources (submodule `vendor/R`: `src/main/RNG.c`,
//! `random.c`, `unique.c`, `sort.c`, `src/nmath/rpois.c`, `qnorm.c`, `sexp.c`) because no
//! crate provides it: `set.seed`'s initial LCG scrambling (which writes the
//! raw 624-word MT state — injected into `rand_mt` by tempering the words and
//! using [[`rand_mt::Mt::recover`]], whose first output triggers
//! a refill exactly as R's `mti = N`), the `fixup` clamp to the open unit
//! interval, `R_unif_index` rejection sampling, the `sample()` algorithms,
//! `revsort`, Walker's alias method, `qnorm` (AS 241, which `statrs`'s
//! inverse CDF does not reproduce bit-for-bit) and `rpois`.
//!
//! # Conventions
//!
//! * Integer results of sampling functions are **0-based** (R's value minus
//!   one) so they can index Rust slices directly.
//! * `R`'s quirk: `sample(x, ...)` with `length(x) == 1` and numeric
//!   `x >= 1` samples from `1:x` instead of returning `x`.  Callers must
//!   handle this themselves; this module only offers `sample.int`-style
//!   functions.
//! * `sample.int(n, k)` uses an alternative hash-based algorithm in R when
//!   `n > 1e7 && k <= n/2` (no replacement, no prob): that is implemented
//!   in [`RRng::sample_int`].  Supported population sizes are < 2^31 for
//!   weighted sampling (R uses `int`), and up to 2^53 for the uniform
//!   algorithms.
//! * `libm` functions (`exp`, `log`, `pow`) are those of the platform; R
//!   uses the same, so bit-identity holds when both link the same glibc.

// Numeric constants are copied verbatim from R's C sources (kept at full
// precision on purpose, including ones that resemble std constants).
#![allow(clippy::excessive_precision, clippy::approx_constant)]

use crate::error::{Error, Result};
use rand_mt::Mt;

const I2_32M1: f64 = 2.328306437080797e-10;
const MT_SCALE: f64 = 2.3283064365386963e-10;

fn temper(mut y: u32) -> u32 {
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c_5680;
    y ^= (y << 15) & 0xefc6_0000;
    y ^= y >> 18;
    y
}

/// R's `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` generator.
#[derive(Clone, Debug)]
pub struct RRng {
    mt: Mt,
}

impl RRng {
    /// Equivalent of `set.seed(seed)`.
    pub fn new(seed: i32) -> RRng {
        let mut r = RRng {
            mt: Mt::new_unseeded(),
        };
        r.set_seed(seed);
        r
    }

    /// Re-seed in place: `set.seed(seed)`.
    pub fn set_seed(&mut self, seed: i32) {
        // RNG_Init: 50 scrambling rounds, then 625 outputs; the first
        // (i_seed[0], the "mti" slot) is overwritten by FixupSeeds with 624.
        let mut s = seed as u32;
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        s = s.wrapping_mul(69069).wrapping_add(1); // i_seed[0]
        let mut state = [0u32; 624];
        for w in state.iter_mut() {
            s = s.wrapping_mul(69069).wrapping_add(1);
            *w = s;
        }
        // `recover` untempers its input into the raw state and sets the
        // position to N, so the next draw refills the state like R.
        // The state cannot be all zero here (LCG output), so this never fails.
        self.mt =
            Mt::recover(state.iter().map(|&w| temper(w))).unwrap_or_else(|_| Mt::new_unseeded());
    }

    /// `unif_rand()`: uniform on the open interval (0, 1), including R's
    /// `fixup`.
    #[inline]
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.mt.next_u32() as f64 * MT_SCALE;
        if x <= 0.0 {
            0.5 * I2_32M1
        } else if 1.0 - x <= 0.0 {
            1.0 - 0.5 * I2_32M1
        } else {
            x
        }
    }

    /// `R_unif_index(dn)` with `sample.kind = "Rejection"`: a uniform
    /// integer in `[0, dn)` as `f64`.  Note that it consumes random numbers
    /// even for `dn == 1`.
    pub fn unif_index(&mut self, dn: f64) -> f64 {
        if dn <= 0.0 {
            return 0.0;
        }
        // bits = ceil(log2(dn)), exact for integral dn
        let bits = if dn <= 1.0 {
            0
        } else if dn <= 9007199254740992.0 && dn.fract() == 0.0 {
            64 - ((dn as u64) - 1).leading_zeros()
        } else {
            dn.log2().ceil() as u32
        };
        loop {
            let dv = self.rbits(bits);
            if dn > dv {
                return dv;
            }
        }
    }

    fn rbits(&mut self, bits: u32) -> f64 {
        let mut v: i64 = 0;
        let mut n = 0;
        while n <= bits {
            let v1 = (self.unif_rand() * 65536.0).floor() as i64;
            v = v.wrapping_mul(65536).wrapping_add(v1);
            n += 16;
        }
        (v & ((1i64 << bits) - 1)) as f64
    }

    /// `runif(n)`.
    pub fn runif(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.unif_rand()).collect()
    }

    /// `sample.int(n, k, replace = FALSE)`; 0-based result.
    ///
    /// Uses R's partial Fisher–Yates for `n <= 1e7` or `k > n/2`, and the
    /// hash-based rejection algorithm (`do_sample2`) otherwise, exactly as
    /// `sample.int`'s default `useHash`.
    pub fn sample_int(&mut self, n: usize, k: usize) -> Result<Vec<usize>> {
        if k > n {
            return Err(Error::InvalidArgument(
                "cannot take a sample larger than the population when 'replace = FALSE'".into(),
            ));
        }
        if (n as f64) > 1e7 && (k as f64) <= (n as f64) / 2.0 {
            return Ok(self.sample_int_hash(n, k));
        }
        let dn = n as f64;
        if k < 2 {
            return Ok((0..k).map(|_| self.unif_index(dn) as usize).collect());
        }
        let mut x: Vec<usize> = (0..n).collect();
        let mut m = n;
        let mut out = Vec::with_capacity(k);
        for _ in 0..k {
            let j = self.unif_index(m as f64) as usize;
            out.push(x[j]);
            m -= 1;
            x[j] = x[m];
        }
        Ok(out)
    }

    /// `do_sample2`: draws with rejection of duplicates (at most 100 tries
    /// per element, after which the last — possibly duplicate — draw is
    /// kept, as in R).
    fn sample_int_hash(&mut self, n: usize, k: usize) -> Vec<usize> {
        use std::collections::HashSet;
        let dn = n as f64;
        let mut seen: HashSet<usize> = HashSet::with_capacity(k);
        let mut out = Vec::with_capacity(k);
        for _ in 0..k {
            let mut v = 0usize;
            for _ in 0..100 {
                v = self.unif_index(dn) as usize;
                if seen.insert(v) {
                    break;
                }
            }
            out.push(v);
        }
        out
    }

    /// `sample.int(n, k, replace = TRUE)`; 0-based result.
    pub fn sample_int_replace(&mut self, n: usize, k: usize) -> Result<Vec<usize>> {
        if n == 0 && k > 0 {
            return Err(Error::InvalidArgument("invalid first argument".into()));
        }
        let dn = n as f64;
        Ok((0..k).map(|_| self.unif_index(dn) as usize).collect())
    }

    /// `sample(c(TRUE, FALSE), k, replace = TRUE)` style helper: draws `k`
    /// uniform indices in `0..2` (0 = first element).
    pub fn sample_bool_replace(&mut self, k: usize) -> Vec<bool> {
        (0..k).map(|_| self.unif_index(2.0) == 0.0).collect()
    }

    /// `sample.int(n, k, prob = prob)` without replacement; 0-based result.
    ///
    /// Convenience wrapper that builds a [`SortedProbs`] each call; use
    /// [`SortedProbs`] with [`RRng::sample_sorted_no_replace`] to avoid
    /// re-sorting the same probabilities repeatedly.
    pub fn sample_prob_no_replace(&mut self, prob: &[f64], k: usize) -> Result<Vec<usize>> {
        let sp = SortedProbs::new(prob)?;
        self.sample_sorted_no_replace(&sp, k)
    }

    /// Port of `ProbSampleNoReplace` using a pre-sorted probability table.
    /// Produces exactly the draws of `sample.int(n, k, replace = FALSE,
    /// prob = prob)`.
    pub fn sample_sorted_no_replace(&mut self, sp: &SortedProbs, k: usize) -> Result<Vec<usize>> {
        let n = sp.p.len();
        if k > n {
            return Err(Error::InvalidArgument(
                "cannot take a sample larger than the population when 'replace = FALSE'".into(),
            ));
        }
        if k > sp.n_positive {
            return Err(Error::InvalidArgument(
                "too few positive probabilities".into(),
            ));
        }
        let mut p = sp.p.clone();
        let mut perm = sp.perm.clone();
        let mut ans = Vec::with_capacity(k);
        let mut totalmass = 1.0;
        let mut n1 = n as isize - 1;
        for _ in 0..k {
            let rt = totalmass * self.unif_rand();
            let mut mass = 0.0;
            let mut j = 0usize;
            while (j as isize) < n1 {
                mass += p[j];
                if rt <= mass {
                    break;
                }
                j += 1;
            }
            ans.push(perm[j]);
            totalmass -= p[j];
            let n1u = n1.max(0) as usize;
            for kk in j..n1u {
                p[kk] = p[kk + 1];
                perm[kk] = perm[kk + 1];
            }
            n1 -= 1;
        }
        Ok(ans)
    }

    /// `sample.int(n, k, replace = TRUE, prob = prob)`; 0-based result.
    /// Chooses between the cumulative-sum and Walker alias algorithm like R
    /// (Walker when more than 200 entries have `n * p > 0.1`).
    pub fn sample_prob_replace(&mut self, prob: &[f64], k: usize) -> Result<Vec<usize>> {
        let t = ReplaceTable::new(prob)?;
        Ok(self.sample_table(&t, k))
    }

    /// Draw `k` samples with replacement from a prepared table.
    pub fn sample_table(&mut self, t: &ReplaceTable, k: usize) -> Vec<usize> {
        match t {
            ReplaceTable::Cumulative { cum, perm } => {
                let nm1 = cum.len() - 1;
                (0..k)
                    .map(|_| {
                        let ru = self.unif_rand();
                        let mut j = 0;
                        while j < nm1 {
                            if ru <= cum[j] {
                                break;
                            }
                            j += 1;
                        }
                        perm[j]
                    })
                    .collect()
            }
            ReplaceTable::Walker { q, a } => {
                let n = q.len();
                (0..k)
                    .map(|_| {
                        let kk = self.unif_index(n as f64) as usize;
                        let ru = kk as f64 + self.unif_rand();
                        if ru < q[kk] { kk } else { a[kk] }
                    })
                    .collect()
            }
        }
    }

    /// `norm_rand()` with the default `"Inversion"` normal generator.
    pub fn norm_rand(&mut self) -> f64 {
        const BIG: f64 = 134217728.0; // 2^27
        let mut u1 = self.unif_rand();
        u1 = ((BIG * u1) as i32) as f64 + self.unif_rand();
        qnorm_lower(u1 / BIG)
    }

    /// `exp_rand()`: standard exponential variate (Ahrens & Dieter 1972).
    pub fn exp_rand(&mut self) -> f64 {
        const Q: [f64; 16] = [
            0.6931471805599453,
            0.9333736875190459,
            0.9888777961838675,
            0.9984959252914960,
            0.9998292811061389,
            0.9999833164100727,
            0.9999985691438767,
            0.9999998906925558,
            0.9999999924734159,
            0.9999999995283275,
            0.9999999999728814,
            0.9999999999985598,
            0.9999999999999289,
            0.9999999999999968,
            0.9999999999999999,
            1.0000000000000000,
        ];
        let mut a = 0.0;
        let mut u = self.unif_rand();
        while u <= 0.0 || u >= 1.0 {
            u = self.unif_rand();
        }
        loop {
            u += u;
            if u > 1.0 {
                break;
            }
            a += Q[0];
        }
        u -= 1.0;
        if u <= Q[0] {
            return a + u;
        }
        let mut i = 0usize;
        let mut ustar = self.unif_rand();
        let mut umin = ustar;
        loop {
            ustar = self.unif_rand();
            if umin > ustar {
                umin = ustar;
            }
            i += 1;
            if u <= Q[i] {
                break;
            }
        }
        a + umin * Q[0]
    }

    /// `rpois(1, mu)`.  For many draws with the same `mu` build a
    /// [`Poisson`] once.
    pub fn rpois(&mut self, mu: f64) -> Result<u64> {
        Ok(Poisson::new(mu)?.sample(self))
    }
}

/// Lower-tail `qnorm(p, 0, 1)` (Wichura's AS 241 as in R's `qnorm5`) for
/// `0 < p < 1`, non-log.
fn qnorm_lower(p: f64) -> f64 {
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
            + 67265.770927008700853)
            * r
            + 45921.953931549871457)
            * r
            + 13731.693765509461125)
            * r
            + 1971.5909503065514427)
            * r
            + 133.14166789178437745)
            * r
            + 3.387132872796366608)
            / (((((((r * 5226.495278852854561 + 28729.085735721942674) * r
                + 39307.89580009271061)
                * r
                + 21213.794301586595867)
                * r
                + 5394.1960214247511077)
                * r
                + 687.1870074920579083)
                * r
                + 42.313330701600911252)
                * r
                + 1.0)
    } else {
        let lp = if q > 0.0 {
            (0.5 - p + 0.5).ln()
        } else {
            p.ln()
        };
        let mut r = (-lp).sqrt();
        let mut v;
        if r <= 5.0 {
            r -= 1.6;
            v = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                + 0.24178072517745061177)
                * r
                + 1.27045825245236838258)
                * r
                + 3.64784832476320460504)
                * r
                + 5.7694972214606914055)
                * r
                + 4.6303378461565452959)
                * r
                + 1.42343711074968357734)
                / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966)
                    * r
                    + 0.14810397642748007459)
                    * r
                    + 0.68976733498510000455)
                    * r
                    + 1.6763848301838038494)
                    * r
                    + 2.05319162663775882187)
                    * r
                    + 1.0);
        } else {
            // 5 < r <= 27 (r > 27 cannot occur for p = k / 2^27)
            r -= 5.0;
            v = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                + 0.0012426609473880784386)
                * r
                + 0.026532189526576123093)
                * r
                + 0.29656057182850489123)
                * r
                + 1.7848265399172913358)
                * r
                + 5.4637849111641143699)
                * r
                + 6.6579046435011037772)
                / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5)
                    * r
                    + 7.868691311456132591e-4)
                    * r
                    + 0.0148753612908506148525)
                    * r
                    + 0.13692988092273580531)
                    * r
                    + 0.59983220655588793769)
                    * r
                    + 1.0);
        }
        if q < 0.0 {
            v = -v;
        }
        v
    }
}

/// Port of R's `revsort`: sort `a` into descending order by heapsort,
/// permuting `ib` alongside.  The tie order of this (unstable) sort is what
/// weighted `sample()` depends on, so it is ported literally.
pub fn revsort(a: &mut [f64], ib: &mut [usize]) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    // 1-based helpers
    let mut l = (n >> 1) + 1;
    let mut ir = n;
    loop {
        let ra;
        let ii;
        if l > 1 {
            l -= 1;
            ra = a[l - 1];
            ii = ib[l - 1];
        } else {
            ra = a[ir - 1];
            ii = ib[ir - 1];
            a[ir - 1] = a[0];
            ib[ir - 1] = ib[0];
            ir -= 1;
            if ir == 1 {
                a[0] = ra;
                ib[0] = ii;
                return;
            }
        }
        let mut i = l;
        let mut j = l << 1;
        while j <= ir {
            if j < ir && a[j - 1] > a[j] {
                j += 1;
            }
            if ra > a[j - 1] {
                a[i - 1] = a[j - 1];
                ib[i - 1] = ib[j - 1];
                i = j;
                j += i;
            } else {
                j = ir + 1;
            }
        }
        a[i - 1] = ra;
        ib[i - 1] = ii;
    }
}

/// `FixupProb` of `do_sample`: validates and normalises by the sum of the
/// positive entries.  Returns the normalised vector and the number of
/// positive entries.
fn fixup_prob(prob: &[f64]) -> Result<(Vec<f64>, usize)> {
    let mut sum = 0.0;
    let mut npos = 0usize;
    for &p in prob {
        if !p.is_finite() {
            return Err(Error::InvalidArgument("NA in probability vector".into()));
        }
        if p < 0.0 {
            return Err(Error::InvalidArgument("negative probability".into()));
        }
        if p > 0.0 {
            npos += 1;
            sum += p;
        }
    }
    if npos == 0 {
        return Err(Error::InvalidArgument(
            "too few positive probabilities".into(),
        ));
    }
    Ok((prob.iter().map(|&p| p / sum).collect(), npos))
}

/// Probabilities normalised and sorted (descending, via [`revsort`]) once,
/// for repeated weighted sampling **without** replacement.
///
/// R's `ProbSampleNoReplace` re-sorts the same vector on each call; this
/// caches the result, producing identical draws via
/// [`RRng::sample_sorted_no_replace`].
#[derive(Clone, Debug)]
pub struct SortedProbs {
    p: Vec<f64>,
    perm: Vec<usize>,
    n_positive: usize,
}

impl SortedProbs {
    /// Normalise (`FixupProb`) and `revsort` the weights.
    pub fn new(prob: &[f64]) -> Result<SortedProbs> {
        let (mut p, n_positive) = fixup_prob(prob)?;
        let mut perm: Vec<usize> = (0..p.len()).collect();
        revsort(&mut p, &mut perm);
        Ok(SortedProbs {
            p,
            perm,
            n_positive,
        })
    }

    /// Sorted normalised probabilities, the matching permutation (0-based
    /// original indices) and the number of positive probabilities.
    pub fn parts(&self) -> (&[f64], &[usize], usize) {
        (&self.p, &self.perm, self.n_positive)
    }

    /// Number of categories.
    pub fn len(&self) -> usize {
        self.p.len()
    }

    /// `true` if there are no categories.
    pub fn is_empty(&self) -> bool {
        self.p.is_empty()
    }
}

/// Prepared table for weighted sampling **with** replacement.
#[derive(Clone, Debug)]
pub enum ReplaceTable {
    /// `ProbSampleReplace`: sorted cumulative probabilities and permutation.
    Cumulative {
        /// Cumulative sums of the descending-sorted probabilities.
        cum: Vec<f64>,
        /// Original (0-based) index of each sorted entry.
        perm: Vec<usize>,
    },
    /// Walker's alias method (`walker_ProbSampleReplace`).
    Walker {
        /// Acceptance thresholds, already offset by their index.
        q: Vec<f64>,
        /// Alias table (0-based).
        a: Vec<usize>,
    },
}

impl ReplaceTable {
    /// Build the table R would use: Walker's alias method if more than 200
    /// entries satisfy `n * p > 0.1`, the sorted-cumulative method otherwise.
    pub fn new(prob: &[f64]) -> Result<ReplaceTable> {
        let (p, _) = fixup_prob(prob)?;
        let n = p.len();
        let nc = p.iter().filter(|&&x| n as f64 * x > 0.1).count();
        if nc > 200 {
            Ok(Self::walker(&p))
        } else {
            let mut p = p;
            let mut perm: Vec<usize> = (0..n).collect();
            revsort(&mut p, &mut perm);
            for i in 1..n {
                p[i] += p[i - 1];
            }
            Ok(ReplaceTable::Cumulative { cum: p, perm })
        }
    }

    fn walker(p: &[f64]) -> ReplaceTable {
        let n = p.len();
        let mut hl = vec![0usize; n];
        let mut q = vec![0.0f64; n];
        let mut a = vec![0usize; n];
        let mut h = 0usize; // *H++ pointer offset
        let mut l = n; // L pointer offset
        for i in 0..n {
            q[i] = p[i] * n as f64;
            if q[i] < 1.0 {
                hl[h] = i;
                h += 1;
            } else {
                l -= 1;
                hl[l] = i;
            }
        }
        if h > 0 && l < n {
            for k in 0..n - 1 {
                let i = hl[k];
                let j = hl[l];
                a[i] = j;
                q[j] += q[i] - 1.0;
                if q[j] < 1.0 {
                    l += 1;
                }
                if l >= n {
                    break;
                }
            }
        }
        for (i, qi) in q.iter_mut().enumerate() {
            *qi += i as f64;
        }
        ReplaceTable::Walker { q, a }
    }
}

/// Poisson sampler replicating `rpois(n, mu)` for a fixed `mu`
/// (including the persistent per-`mu` tables of R's implementation).
#[derive(Clone, Debug)]
pub struct Poisson {
    mu: f64,
    // mu < 10 state
    m: i32,
    l: usize,
    pp: [f64; 36],
    p0: f64,
    p: f64,
    q: f64,
    // mu >= 10 state
    s: f64,
    d: f64,
    big_l: f64,
    omega: f64,
    b1: f64,
    b2: f64,
    c: f64,
    c0: f64,
    c1: f64,
    c2: f64,
    c3: f64,
}

const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;
const FACT: [f64; 10] = [
    1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0,
];

impl Poisson {
    /// Prepare a sampler; `mu` must be finite and non-negative.
    pub fn new(mu: f64) -> Result<Poisson> {
        if !mu.is_finite() || mu < 0.0 {
            return Err(Error::InvalidArgument(format!("invalid Poisson mean {mu}")));
        }
        let mut z = Poisson {
            mu,
            m: 0,
            l: 0,
            pp: [0.0; 36],
            p0: 0.0,
            p: 0.0,
            q: 0.0,
            s: 0.0,
            d: 0.0,
            big_l: 0.0,
            omega: 0.0,
            b1: 0.0,
            b2: 0.0,
            c: 0.0,
            c0: 0.0,
            c1: 0.0,
            c2: 0.0,
            c3: 0.0,
        };
        if mu >= 10.0 {
            z.s = mu.sqrt();
            z.d = 6.0 * mu * mu;
            z.big_l = (mu - 1.1484).floor();
            z.omega = M_1_SQRT_2PI / z.s;
            z.b1 = 0.0416666666666666667 / mu;
            z.b2 = 0.3 * z.b1 * z.b1;
            z.c3 = 0.1428571428571428571 * z.b1 * z.b2;
            z.c2 = z.b2 - 15.0 * z.c3;
            z.c1 = z.b1 - 6.0 * z.b2 + 45.0 * z.c3;
            z.c0 = 1.0 - z.b1 + 3.0 * z.b2 - 15.0 * z.c3;
            z.c = 0.1069 / mu;
        } else if mu > 0.0 {
            z.m = std::cmp::max(1, mu as i32);
            z.l = 0;
            z.p = (-mu).exp();
            z.q = z.p;
            z.p0 = z.p;
        }
        Ok(z)
    }

    /// Draw one variate (consumes the same random numbers as R).
    pub fn sample(&mut self, rng: &mut RRng) -> u64 {
        let mu = self.mu;
        if mu <= 0.0 {
            return 0;
        }
        if mu < 10.0 {
            return self.sample_small(rng);
        }
        self.sample_big(rng) as u64
    }

    fn sample_small(&mut self, rng: &mut RRng) -> u64 {
        let mu = self.mu;
        loop {
            let u = rng.unif_rand();
            if u <= self.p0 {
                return 0;
            }
            if self.l != 0 {
                let start = if u <= 0.458 {
                    1
                } else {
                    std::cmp::min(self.l as i32, self.m) as usize
                };
                // index loop kept line by line as in R's rpois.c (bit-identical port)
                #[allow(clippy::needless_range_loop)]
                for k in start..=self.l {
                    if u <= self.pp[k] {
                        return k as u64;
                    }
                }
                if self.l == 35 {
                    continue;
                }
            }
            self.l += 1;
            for k in self.l..=35 {
                self.p *= mu / k as f64;
                self.q += self.p;
                self.pp[k] = self.q;
                if u <= self.q {
                    self.l = k;
                    return k as u64;
                }
            }
            self.l = 35;
        }
    }

    fn sample_big(&self, rng: &mut RRng) -> f64 {
        let mu = self.mu;
        let g = mu + self.s * rng.norm_rand();
        let mut pois = -1.0;
        let mut fk = 0.0;
        let mut difmuk = 0.0;
        let mut u = 0.0;
        if g >= 0.0 {
            pois = g.floor();
            if pois >= self.big_l {
                return pois;
            }
            fk = pois;
            difmuk = mu - fk;
            u = rng.unif_rand();
            if self.d * u >= difmuk * difmuk * difmuk {
                return pois;
            }
        }
        let mut first = g >= 0.0; // enter Step F with kflag = 0
        let mut e = 0.0;
        loop {
            let kflag;
            if first {
                kflag = 0;
                first = false;
            } else {
                e = rng.exp_rand();
                u = 2.0 * rng.unif_rand() - 1.0;
                let t = 1.8 + if u >= 0.0 { e.abs() } else { -e.abs() };
                if t > -0.6744 {
                    pois = (mu + self.s * t).floor();
                    fk = pois;
                    difmuk = mu - fk;
                    kflag = 1;
                } else {
                    continue;
                }
            }
            // Step F
            let px;
            let py;
            if pois < 10.0 {
                px = -mu;
                py = mu.powf(pois) / FACT[pois as usize];
            } else {
                let mut del = 0.0833333333333333333 / fk;
                del *= 1.0 - 4.8 * del * del;
                let v = difmuk / fk;
                if v.abs() <= 0.25 {
                    px = fk
                        * v
                        * v
                        * (((((((0.1250060 * v + -0.1384794) * v + 0.1421878) * v + -0.1661269)
                            * v
                            + 0.2000118)
                            * v
                            + -0.2500068)
                            * v
                            + 0.3333333)
                            * v
                            + -0.5)
                        - del;
                } else {
                    px = fk * (1.0 + v).ln() - difmuk - del;
                }
                py = M_1_SQRT_2PI / fk.sqrt();
            }
            let mut x = (0.5 - difmuk) / self.s;
            x *= x;
            let fx = -0.5 * x;
            let fy = self.omega * (((self.c3 * x + self.c2) * x + self.c1) * x + self.c0);
            if kflag > 0 {
                if self.c * u.abs() <= py * (px + e).exp() - fy * (fx + e).exp() {
                    break;
                }
            } else if fy - u * fy <= py * (px - fx).exp() {
                break;
            }
        }
        pois
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn set_seed_matches_known_runif() {
        // R: set.seed(1); runif(3) -> 0.2655087 0.3721239 0.5728534
        let mut r = RRng::new(1);
        let v = r.runif(3);
        assert!((v[0] - 0.2655087).abs() < 1e-7);
        assert!((v[1] - 0.3721239).abs() < 1e-7);
        assert!((v[2] - 0.5728534).abs() < 1e-7);
        // R: set.seed(42); runif(1) -> 0.914806
        let mut r = RRng::new(42);
        assert!((r.unif_rand() - 0.914806).abs() < 1e-6);
    }

    #[test]
    fn sample_is_permutation() {
        let mut r = RRng::new(7);
        let mut s = r.sample_int(10, 10).unwrap();
        s.sort_unstable();
        assert_eq!(s, (0..10).collect::<Vec<_>>());
        assert!(r.sample_int(3, 4).is_err());
    }

    #[test]
    fn revsort_descending() {
        let mut a = vec![0.1, 0.5, 0.2, 0.5, 0.05];
        let mut ib: Vec<usize> = (0..5).collect();
        revsort(&mut a, &mut ib);
        assert!(a.windows(2).all(|w| w[0] >= w[1]));
        let mut s = ib.clone();
        s.sort_unstable();
        assert_eq!(s, vec![0, 1, 2, 3, 4]);
    }

    #[test]
    fn weighted_validation() {
        let mut r = RRng::new(1);
        assert!(r.sample_prob_no_replace(&[0.0, 0.0], 1).is_err());
        assert!(r.sample_prob_no_replace(&[1.0, 0.0], 2).is_err());
        assert!(r.sample_prob_no_replace(&[1.0, -1.0], 1).is_err());
        assert!(r.sample_prob_no_replace(&[1.0, f64::NAN], 1).is_err());
    }

    #[test]
    fn cached_equals_uncached() {
        let w: Vec<f64> = (1..=30).map(|i| (i % 7 + 1) as f64).collect();
        let sp = SortedProbs::new(&w).unwrap();
        let mut a = RRng::new(5);
        let mut b = RRng::new(5);
        for _ in 0..5 {
            assert_eq!(
                a.sample_sorted_no_replace(&sp, 4).unwrap(),
                b.sample_prob_no_replace(&w, 4).unwrap()
            );
        }
    }

    #[test]
    fn poisson_mean_roughly_right() {
        let mut r = RRng::new(3);
        for &mu in &[0.5, 3.0, 12.0, 80.0] {
            let mut p = Poisson::new(mu).unwrap();
            let n = 20000;
            let s: f64 = (0..n).map(|_| p.sample(&mut r) as f64).sum();
            assert!((s / n as f64 - mu).abs() < 0.1 * mu.max(1.0), "mu={mu}");
        }
        assert!(Poisson::new(-1.0).is_err());
    }
}
