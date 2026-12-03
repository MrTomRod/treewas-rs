//! Significance thresholds and p-values (port of `get.sig.snps` and
//! `.get.p.vals` in `get.sig.snps.R`) plus the per-test result table of the
//! `treeWAS()` driver (the `G1P1 <- G0P0 <- ...` block).
//!
//! # Faithfully ported R oddities
//!
//! * **`n.tests` is always 1.**  `get.sig.snps` computes
//!   `n.tests <- length(test)` where `test` is a single string, so the
//!   Bonferroni correction divides `p.value` by the number of *loci*
//!   (`length(corr.dat)`) only, not by loci x tests.  This is the default
//!   ([`SigOptions::n_tests`] = 1); set it to 3 to correct for the three
//!   tests.
//! * **The FDR branch is statistically odd.**  It computes p-values of the
//!   null scores *against themselves* (`ecdf(|sim|)(|sim|)`, i.e. the
//!   *lower* tail), sorts them decreasingly, applies Benjamini-Hochberg with
//!   `n = length * n.tests`, takes the `1 - p.value` quantile of the
//!   adjusted values, and uses *that* as a probability for
//!   `quantile(|sim|, p.thresh)`.  The R source itself questions this
//!   ("CHECK--IS THIS THE CORRECT MT APPROACH FOR FDR???").  It is ported
//!   literally.
//! * `min.p` is `1/length(corr.sim)` (see [`SigResult::min_p`]).
//!
//! # Sensitivity to tied scores
//!
//! Scores take few distinct values (terminal scores on few individuals,
//! rank-transformed phenotypes, ML reconstructions), and real and null scores
//! that "should" be equal can differ in the last bits depending on the
//! summation order (and, for continuous phenotypes, on the last bits of the
//! reconstructed ancestral values).  Under R's definition (`1 - ecdf`, strict
//! `>` threshold) a last-bit difference decides which side of a tie a score
//! falls on, so p-values (not the thresholds, and in practice not the
//! significant sets) of tied scores are *not* reproducible across
//! implementations or summation modes; R's own p-values are arbitrary in the
//! same way.  [`PValueKind::MonteCarlo`] (the Native default) removes the
//! sensitivity with a relative tie tolerance; the R definition is kept in the
//! R modes for parity.
//!
//! # `NaN` scores
//!
//! In R, a `NaN`/`NA` in `corr.sim` makes `quantile()` stop with
//! `missing values and NaN's not allowed if 'na.rm' is FALSE` (and `density()`
//! with `'x' contains missing values`), so the whole run aborts; a `NaN` in
//! `corr.dat` only yields an `NA` p-value and is never significant
//! (`which(abs(NA) > thresh)` drops it).  Null `NaN`s occur e.g. for
//! `correct.prop = TRUE` when a simulated locus is monomorphic.
//!
//! Default here ([`NanPolicy::Drop`], documented deviation): `NaN`s are
//! dropped from `corr.sim` as with `na.rm = TRUE` (the ecdf/`p.vals` of R
//! already ignores them; `min_p` and the FDR sample size then use the
//! number of non-`NaN` null scores) and the number dropped is reported in
//! [`SigResult::n_nan_sim`].  [`NanPolicy::Error`] reproduces R's error.

//! # Step-up FDR corrections ([`Correction::Bh`], [`Correction::By`])
//!
//! `treewas-rs` extends R treeWAS with proper step-up false discovery rate
//! procedures applied per test to the real-locus p-values (`p_vals`):
//!
//! * [`Correction::Bh`]: Benjamini & Hochberg (1995) via [`p_adjust_bh`],
//!   valid under independence or positive regression dependence on a subset
//!   (PRDS).
//! * [`Correction::By`]: Benjamini & Yekutieli (2001) via [`p_adjust_by`],
//!   valid under arbitrary dependence at the cost of the harmonic factor
//!   `c(m) = sum_{k=1..=m} 1/k`.
//!
//! `m` is the number of non-`NaN` observed loci multiplied by `n_tests`
//! (`NaN` p-values are excluded from `m`, matching R's `p.adjust`; `n_tests`
//! defaults to 1 per test as in R).  A locus is significant iff its adjusted
//! q-value satisfies `q <= p_value` (matching `statsmodels` `multipletests`
//! and R's `p.adjust(p, ...) <= alpha`).  Because `p_vals` is monotone
//! non-increasing in `|score|` and `q_vals` is monotone non-decreasing in
//! `p_vals`, every rejected locus has `|score|` strictly greater than every
//! non-rejected finite locus; [`SigResult::threshold`] is set to the largest
//! non-rejected finite `|score|` (or `0.0`/`-1.0` if all loci are rejected;
//! or `max(|corr_dat|, max(|corr_sim|))` if no locus is rejected) so that
//! downstream `|score| > threshold` reproduces the exact `{q <= p_value}` set
//! with a finite, JSON-safe threshold.

use crate::data::{NA, SnpMatrix};
use crate::error::{Error, Result};
use crate::rstats::{
    Ecdf, Sorted, density_grid, harmonic_number, order_decreasing, p_adjust_bh, p_adjust_by,
    rescale01,
};
use rayon::prelude::*;

/// `p.value.correct`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Correction {
    /// `"bonf"`: divide `p.value` by `length(corr.dat) * n.tests`.
    #[default]
    Bonferroni,
    /// `"fdr"`: the (odd) literal port described in the module docs.
    Fdr,
    /// `"bh"`: Benjamini–Hochberg (1995) step-up FDR control on the per-locus
    /// p-values (rejects `q <= p_value`).
    Bh,
    /// `"by"`: Benjamini–Yekutieli (2001) step-up FDR control under arbitrary
    /// dependence (`c(m) = sum_{k=1..=m} 1/k`; rejects `q <= p_value`).
    By,
    /// `FALSE`: no correction.
    None,
}

impl Correction {
    /// `true` for the step-up FDR procedures ([`Correction::Bh`] and
    /// [`Correction::By`]).
    pub fn is_step_up_fdr(self) -> bool {
        matches!(self, Correction::Bh | Correction::By)
    }

    /// Canonical lowercase CLI / report name.
    pub fn as_str(self) -> &'static str {
        match self {
            Correction::Bonferroni => "bonf",
            Correction::Fdr => "fdr",
            Correction::Bh => "bh",
            Correction::By => "by",
            Correction::None => "none",
        }
    }
}

/// `p.value.by`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum By {
    /// `"count"`: quantiles of the null scores.
    #[default]
    Count,
    /// `"density"`: quantiles of the `density(|sim|)` grid.
    Density,
}

/// Definition of the p-values (and of the tie handling of the significance
/// call).
///
/// **R's definition** (`1 - ecdf(|null|)(|score|)`, fraction of null scores
/// *strictly greater*) can be exactly 0 and treats last-bit differences of
/// tied scores as real differences (scores that "should" be equal differ by an
/// ulp depending on summation order, so which side of a tie they fall on is
/// arbitrary).  It is kept for the R compatibility modes.
///
/// **Monte-Carlo p-values** (Native): `(1 + #{|null| >= |score|}) / (n_null +
/// 1)` (Phipson & Smyth 2010): never 0, ties count against significance, and
/// "equal" means equal up to a relative tolerance of `1e-10` of the largest
/// null score (real score differences are at least of order `1/n²`, rounding
/// noise of the sums is `~1e-15`), so rounding noise cannot decide a tie.  The
/// significance call `|score| > threshold` uses the same tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PValueKind {
    /// `1 - ecdf(|null|)(|score|)` (R).
    #[default]
    R,
    /// Monte-Carlo p-value with tie tolerance.
    MonteCarlo,
}

/// Relative tie tolerance of [`PValueKind::MonteCarlo`] (times the largest
/// null score).
pub const TIE_TOLERANCE: f64 = 1e-10;

/// How to treat `NaN` in the null scores (see module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum NanPolicy {
    /// Drop them (like `na.rm = TRUE`); count them in the result.
    #[default]
    Drop,
    /// Fail like R's `quantile()`.
    Error,
}

/// Options of [`get_sig_snps`].
#[derive(Clone, Copy, Debug)]
pub struct SigOptions {
    /// Nominal significance level (`p.value`, default 0.01).
    pub p_value: f64,
    /// `p.value.correct`.
    pub correction: Correction,
    /// `p.value.by`.
    pub by: By,
    /// `n.tests` (1 in R, see module docs).
    pub n_tests: usize,
    /// `NaN` handling.
    pub nan_policy: NanPolicy,
    /// p-value definition.
    pub pvalue: PValueKind,
}

impl Default for SigOptions {
    fn default() -> Self {
        SigOptions {
            p_value: 0.01,
            correction: Correction::Bonferroni,
            by: By::Count,
            n_tests: 1,
            nan_policy: NanPolicy::Drop,
            pvalue: PValueKind::R,
        }
    }
}

/// Result of [`get_sig_snps`] (the list returned by `get.sig.snps`, minus the
/// echoed inputs).
#[derive(Clone, Debug)]
pub struct SigResult {
    /// `sig.thresh`: score threshold on `|score|`.  For [`Correction::Bh`]
    /// and [`Correction::By`] this is chosen so that `|score| > threshold`
    /// reproduces the exact `{q <= p_value}` set (see module docs).
    pub threshold: f64,
    /// `p.vals`: per-locus p-values (`1 - ecdf(|corr.sim|)(|corr.dat|)` in
    /// [`PValueKind::R`], or Monte Carlo `(1 + #{|sim| >= |score|}) / (N + 1)`
    /// in [`PValueKind::MonteCarlo`]; `NaN` for `NaN` scores).
    pub p_vals: Vec<f64>,
    /// Adjusted q-values (`Some` for [`Correction::Bh`] and [`Correction::By`],
    /// `None` for [`Correction::Bonferroni`], [`Correction::Fdr`] and
    /// [`Correction::None`]).  `NaN` for `NaN` scores.
    pub q_vals: Option<Vec<f64>>,
    /// `sig.snps`: 0-based indices of the significant loci, by decreasing
    /// `|score|` (ties in locus order, as R's stable `order`).
    pub sig_indices: Vec<usize>,
    /// `sig.snps.names`.
    pub sig_names: Vec<String>,
    /// `sig.corrs` (signed scores).
    pub sig_corrs: Vec<f64>,
    /// `sig.p.vals`.
    pub sig_p_vals: Vec<f64>,
    /// Adjusted q-values of the significant loci (`Some` iff [`q_vals`](Self::q_vals)
    /// is `Some`).
    pub sig_q_vals: Option<Vec<f64>>,
    /// Smallest resolvable p-value: `1 / (N + 1)` in [`PValueKind::MonteCarlo`],
    /// `1 / N` in [`PValueKind::R`], where `N` is the number of non-`NaN` null
    /// scores.
    pub min_p: f64,
    /// Number of `NaN` null scores dropped.
    pub n_nan_sim: usize,
    /// Number of `NaN` observed scores (never significant).
    pub n_nan_dat: usize,
}

/// Check whether the Monte Carlo p-value floor `1 / (n_null + 1)` limits
/// step-up FDR resolution at `(correction, level, m)` and return a
/// human-readable warning if so.
///
/// Only applies to [`Correction::Bh`] and [`Correction::By`] under
/// [`PValueKind::MonteCarlo`] (the `Native` mode); returns `None` for
/// [`PValueKind::R`], for [`Correction::Bonferroni`] / [`Correction::Fdr`] /
/// [`Correction::None`] (whose threshold is a score quantile rather than a
/// p-value cutoff), or when `m == 0` or `n_null == 0`.
///
/// `K` loci at the floor are rejected only if `(c * m / K) * floor <= level`
/// (`c = 1` for BH, `c = H_m` for BY).  Warns if the minimum number of
/// floor-level loci needed (`k_min = ceil(floor * m * c / level)`) exceeds 1.
pub fn mc_resolution_warning(
    correction: Correction,
    pvalue: PValueKind,
    level: f64,
    m: usize,
    n_null: usize,
) -> Option<String> {
    if pvalue != PValueKind::MonteCarlo || m == 0 || n_null == 0 || !(level > 0.0 && level < 1.0) {
        return None;
    }
    let floor = 1.0 / (n_null as f64 + 1.0);
    match correction {
        Correction::Bh | Correction::By => {
            let c = if correction == Correction::By {
                harmonic_number(m)
            } else {
                1.0
            };
            let label = if correction == Correction::By {
                "BY"
            } else {
                "BH"
            };
            let mut k_min = (floor * (m as f64) * c / level).ceil().max(1.0) as u64;
            while k_min > 1 && (c * (m as f64) / ((k_min - 1) as f64)) * floor <= level {
                k_min -= 1;
            }
            while k_min < (1u64 << 52) && (c * (m as f64) / (k_min as f64)) * floor > level {
                k_min += 1;
            }
            if k_min > 1 {
                let needed_1 = ((m as f64) * c / level).ceil() as u64;
                if k_min > m as u64 {
                    Some(format!(
                        "{label}: Monte Carlo p-value floor 1/(N+1) = {floor:.3e} \
                         (N = {n_null} null loci, m = {m}) is too coarse to reject any locus \
                         at q <= {level} (need at least {k_min} > {m} floor-level loci); \
                         increase --n-snps-sim (e.g. >= {needed_1} to allow rejecting 1 locus)"
                    ))
                } else {
                    Some(format!(
                        "{label}: Monte Carlo p-value floor 1/(N+1) = {floor:.3e} \
                         (N = {n_null} null loci, m = {m}) requires at least {k_min} \
                         floor-level loci to reject at q <= {level}; \
                         increase --n-snps-sim (e.g. >= {needed_1} to allow rejecting 1 locus)"
                    ))
                }
            } else {
                None
            }
        }
        Correction::Bonferroni | Correction::Fdr | Correction::None => None,
    }
}

/// `.get.p.vals(corr.sim, corr.dat, fisher.test = FALSE)`:
/// `1 - ecdf(|corr.sim|)(|corr.dat|)`.  `NaN` in `corr.sim` is ignored (as
/// `sort()` in `ecdf` does); `NaN` in `corr.dat` gives `NaN`.
pub fn get_p_vals(corr_sim: &[f64], corr_dat: &[f64]) -> Result<Vec<f64>> {
    let sim: Vec<f64> = corr_sim
        .iter()
        .filter(|v| !v.is_nan())
        .map(|v| v.abs())
        .collect();
    let e = Ecdf::new(&sim)?;
    let dat: Vec<f64> = corr_dat.iter().map(|v| v.abs()).collect();
    Ok(e.one_minus_eval(&dat))
}

/// Port of `get.sig.snps(corr.dat, corr.sim, snps.names, test, p.value,
/// p.value.correct, p.value.by)` for the three treeWAS tests (not
/// `"fisher"`), extended with [`Correction::Bh`] and [`Correction::By`].
///
/// `names` are the locus names, one per entry of `corr_dat`.
pub fn get_sig_snps(
    corr_dat: &[f64],
    corr_sim: &[f64],
    names: &[String],
    opts: &SigOptions,
) -> Result<SigResult> {
    if names.len() != corr_dat.len() {
        return Err(Error::InvalidArgument(
            "get_sig_snps: names and corr_dat differ in length".into(),
        ));
    }
    let n_nan_sim = corr_sim.iter().filter(|v| v.is_nan()).count();
    if n_nan_sim > 0 && opts.nan_policy == NanPolicy::Error {
        return Err(Error::InvalidData(
            "missing values and NaN's not allowed in quantile() (NaN in corr.sim)".into(),
        ));
    }
    let n_nan_dat = corr_dat.iter().filter(|v| v.is_nan()).count();
    let abs_sim: Vec<f64> = corr_sim
        .iter()
        .filter(|v| !v.is_nan())
        .map(|v| v.abs())
        .collect();
    if abs_sim.is_empty() {
        return Err(Error::InvalidData(
            "no (non-NaN) simulated scores to derive a threshold from".into(),
        ));
    }
    let sorted = Sorted::new(&abs_sim)?;
    drop(abs_sim);
    let n_tests = opts.n_tests.max(1);
    let abs_dat: Vec<f64> = corr_dat.par_iter().map(|v| v.abs()).collect();
    let mc = opts.pvalue == PValueKind::MonteCarlo;

    let (threshold, p_vals, q_vals, mut idx, n_null) = if opts.correction.is_step_up_fdr() {
        let ecdf_sim = Ecdf::from_sorted(sorted)?;
        let tol = if mc {
            TIE_TOLERANCE * ecdf_sim.max().max(1e-300)
        } else {
            0.0
        };
        let n_null = ecdf_sim.n() as f64;
        let p_vals: Vec<f64> = if mc {
            abs_dat
                .par_iter()
                .map(|&a| {
                    if a.is_nan() {
                        f64::NAN
                    } else {
                        (1 + ecdf_sim.count_ge(a - tol)) as f64 / (n_null + 1.0)
                    }
                })
                .collect()
        } else {
            ecdf_sim.one_minus_eval(&abs_dat)
        };
        let n_valid = corr_dat.len() - n_nan_dat;
        let m = n_valid * n_tests;
        let qv = match opts.correction {
            Correction::Bh => p_adjust_bh(&p_vals, m)?,
            Correction::By => p_adjust_by(&p_vals, m)?,
            _ => unreachable!(),
        };
        // Reject iff q <= p_value (NaN <= p_value is false).
        let idx: Vec<usize> = (0..abs_dat.len())
            .filter(|&i| qv[i] <= opts.p_value)
            .collect();
        let threshold = if idx.is_empty() {
            // No locus rejected: max of observed finite |scores| and max null |score|,
            // so `|score| > threshold` is false for every locus and threshold is finite.
            abs_dat
                .iter()
                .copied()
                .filter(|v| !v.is_nan())
                .fold(ecdf_sim.max(), f64::max)
        } else {
            // Because p is non-increasing in |score| and q is non-decreasing in p,
            // every rejected locus has |score| strictly above every non-rejected finite locus.
            let mut max_nonrej: Option<f64> = None;
            let mut min_rej = f64::INFINITY;
            for (i, &a) in abs_dat.iter().enumerate() {
                if a.is_nan() {
                    continue;
                }
                if qv[i] <= opts.p_value {
                    if a < min_rej {
                        min_rej = a;
                    }
                } else {
                    max_nonrej = Some(match max_nonrej {
                        Some(cur) => cur.max(a),
                        None => a,
                    });
                }
            }
            match max_nonrej {
                Some(v) => {
                    debug_assert!(
                        min_rej > v,
                        "step-up FDR monotonicity violated: min_rej={min_rej} <= max_nonrej={v}"
                    );
                    v
                }
                None => {
                    // All non-NaN loci rejected: finite threshold strictly below min_rej.
                    if min_rej > 0.0 { 0.0 } else { -1.0 }
                }
            }
        };
        (threshold, p_vals, Some(qv), idx, n_null)
    } else {
        // quantile of |sim| (count) or of the density grid (density)
        let grid = match opts.by {
            By::Density => Some(Sorted::new(&density_grid(sorted.as_slice())?.x)?),
            By::Count => None,
        };
        let q = |p: f64| -> Result<f64> {
            match &grid {
                None => sorted.quantile7(p),
                Some(g) => g.quantile7(p),
            }
        };
        let (threshold, ecdf_sim) = match opts.correction {
            Correction::Bonferroni | Correction::None => {
                let mut p = opts.p_value;
                if opts.correction == Correction::Bonferroni {
                    p /= (corr_dat.len() * n_tests) as f64;
                }
                let t = q(1.0 - p)?;
                (t, Ecdf::from_sorted(sorted)?)
            }
            Correction::Fdr => {
                let ecdf_sim = Ecdf::from_sorted(sorted.clone())?;
                // p.vals <- .get.p.vals(abs(sim), NULL, fisher.test = TRUE)  (lower tail, vs itself)
                let mut p_vals = ecdf_sim.at_sample_points();
                p_vals.reverse(); // sort(decreasing = TRUE)
                let p_fdr = p_adjust_bh(&p_vals, p_vals.len() * n_tests)?;
                let p_thresh = Sorted::new(&p_fdr)?.quantile7(1.0 - opts.p_value)?;
                (q(p_thresh)?, ecdf_sim)
            }
            Correction::Bh | Correction::By => unreachable!(),
        };
        let tol = if mc {
            TIE_TOLERANCE * ecdf_sim.max().max(1e-300)
        } else {
            0.0
        };
        let n_null = ecdf_sim.n() as f64;
        let p_vals: Vec<f64> = if mc {
            abs_dat
                .par_iter()
                .map(|&a| {
                    if a.is_nan() {
                        f64::NAN
                    } else {
                        (1 + ecdf_sim.count_ge(a - tol)) as f64 / (n_null + 1.0)
                    }
                })
                .collect()
        } else {
            ecdf_sim.one_minus_eval(&abs_dat)
        };
        // which(abs(corr.dat) > thresh): NaN compares false
        let idx: Vec<usize> = (0..abs_dat.len())
            .filter(|&i| abs_dat[i] > threshold + tol)
            .collect();
        (threshold, p_vals, None, idx, n_null)
    };
    let sub: Vec<f64> = idx.iter().map(|&i| abs_dat[i]).collect();
    let ord = order_decreasing(&sub);
    idx = ord.iter().map(|&k| idx[k]).collect();
    let sig_q_vals = q_vals
        .as_ref()
        .map(|qv| idx.iter().map(|&i| qv[i]).collect());
    Ok(SigResult {
        threshold,
        sig_names: idx.iter().map(|&i| names[i].clone()).collect(),
        sig_corrs: idx.iter().map(|&i| corr_dat[i]).collect(),
        sig_p_vals: idx.iter().map(|&i| p_vals[i]).collect(),
        sig_q_vals,
        sig_indices: idx,
        p_vals,
        q_vals,
        min_p: if mc {
            1.0 / (n_null + 1.0)
        } else {
            1.0 / n_null
        },
        n_nan_sim,
        n_nan_dat,
    })
}

// ---------------------------------------------------------------------------
// per-test result table (treeWAS.R, "G1P1 <- G0P0 <- G1P0 <- G0P1 <- NA" block)
// ---------------------------------------------------------------------------

/// Contingency counts of a significant locus for a binary phenotype
/// (`G1P1`, `G0P0`, `G1P0`, `G0P1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BinaryCounts {
    /// Genotype 1, phenotype 1.
    pub g1p1: u32,
    /// Genotype 0, phenotype 0.
    pub g0p0: u32,
    /// Genotype 1, phenotype 0.
    pub g1p0: u32,
    /// Genotype 0, phenotype 1.
    pub g0p1: u32,
}

/// `G1P1/G0P0/G1P0/G0P1` for the loci `loci` (0-based columns of `snps`).
///
/// `phen` is the phenotype of the rows of `snps` (`NaN` = `NA`) with exactly
/// two distinct values; as in R (`as.numeric(as.factor(phen))` then
/// `rescale(to = c(0, 1))`) the smaller value is phenotype 0 and the larger
/// 1.  `NA` genotypes/phenotypes are not counted.
pub fn binary_counts(snps: &SnpMatrix, phen: &[f64], loci: &[usize]) -> Result<Vec<BinaryCounts>> {
    if phen.len() != snps.n_rows() {
        return Err(Error::InvalidData(
            "phenotype length differs from the number of rows of snps".into(),
        ));
    }
    let mut lv: Vec<f64> = phen.iter().copied().filter(|v| !v.is_nan()).collect();
    lv.sort_unstable_by(|a, b| a.total_cmp(b));
    lv.dedup();
    if lv.len() != 2 {
        return Err(Error::InvalidArgument(
            "binary_counts needs a phenotype with exactly two levels".into(),
        ));
    }
    let p01 = rescale01(phen); // 0 / 1 / NaN
    loci.iter()
        .map(|&j| {
            if j >= snps.n_cols() {
                return Err(Error::InvalidArgument(format!("locus {j} out of range")));
            }
            let col = snps.col(j);
            let mut c = BinaryCounts {
                g1p1: 0,
                g0p0: 0,
                g1p0: 0,
                g0p1: 0,
            };
            for (&g, &p) in col.iter().zip(&p01) {
                if g == NA || p.is_nan() {
                    continue;
                }
                match (g, p == 1.0) {
                    (1, true) => c.g1p1 += 1,
                    (0, false) => c.g0p0 += 1,
                    (1, false) => c.g1p0 += 1,
                    _ => c.g0p1 += 1,
                }
            }
            Ok(c)
        })
        .collect()
}

/// Contingency table columns of significant loci for a categorical
/// phenotype: `G0P<level>`, `G1P<level>` for every phenotype level.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CategoricalCounts {
    /// Column names (`G0P<l1>`, `G1P<l1>`, `G0P<l2>`, ...).
    pub columns: Vec<String>,
    /// One row of counts per requested locus, in `columns` order.
    pub rows: Vec<Vec<u32>>,
}

/// The `table(phen, snps[, e])` columns of the categorical branch.
///
/// `level_of[i]` is the index into `level_labels` of individual `i`'s
/// phenotype (`None` = `NA`); `level_labels` must be in R's factor level
/// order (the order of `levels(phen.input)`).  Unlike R (whose `table`
/// silently drops a genotype value that does not occur in the *locus*, which
/// makes the result ragged), all four... all `2 * levels` columns are always
/// produced.
pub fn categorical_counts(
    snps: &SnpMatrix,
    level_of: &[Option<usize>],
    level_labels: &[String],
    loci: &[usize],
) -> Result<CategoricalCounts> {
    if level_of.len() != snps.n_rows() {
        return Err(Error::InvalidData(
            "phenotype length differs from the number of rows of snps".into(),
        ));
    }
    let k = level_labels.len();
    let columns: Vec<String> = level_labels
        .iter()
        .flat_map(|l| [format!("G0P{l}"), format!("G1P{l}")])
        .collect();
    let rows = loci
        .iter()
        .map(|&j| {
            if j >= snps.n_cols() {
                return Err(Error::InvalidArgument(format!("locus {j} out of range")));
            }
            let mut r = vec![0u32; 2 * k];
            for (&g, lv) in snps.col(j).iter().zip(level_of) {
                if let (true, Some(l)) = (g != NA, lv) {
                    if *l >= k {
                        return Err(Error::InvalidArgument(
                            "phenotype level index out of range".into(),
                        ));
                    }
                    r[2 * l + g as usize] += 1;
                }
            }
            Ok(r)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(CategoricalCounts { columns, rows })
}

/// Extra columns of the per-test table of significant loci.
#[derive(Clone, Debug, PartialEq)]
pub enum SigExtra {
    /// Continuous/discrete phenotype: `locus`, `p.value`, `score` only.
    None,
    /// Binary phenotype: `G1P1`, `G0P0`, `G1P0`, `G0P1`.
    Binary(Vec<BinaryCounts>),
    /// Categorical phenotype: `G0P<level>` / `G1P<level>`.
    Categorical(CategoricalCounts),
}

/// The `sig.snps` data frame of one test: one row per significant locus,
/// ordered like [`SigResult::sig_indices`].
#[derive(Clone, Debug, PartialEq)]
pub struct SigTable {
    /// `row.names`: locus names.
    pub names: Vec<String>,
    /// `SNP.locus`: **1-based** column positions (as in R).
    pub locus: Vec<usize>,
    /// `p.value`.
    pub p_value: Vec<f64>,
    /// Adjusted q-value (`Some` for [`Correction::Bh`] and [`Correction::By`]).
    pub q_value: Option<Vec<f64>>,
    /// `score`.
    pub score: Vec<f64>,
    /// Phenotype dependent extra columns.
    pub extra: SigExtra,
}

impl SigResult {
    /// Assemble the per-test result table (`None` if no locus is
    /// significant, where R stores the string `"No significant SNPs
    /// found."`).  `extra` is computed from the loci in
    /// [`sig_indices`](Self::sig_indices) with [`binary_counts`] /
    /// [`categorical_counts`] by the caller (see [`SigResult::table_binary`]).
    pub fn table(&self, extra: SigExtra) -> Option<SigTable> {
        if self.sig_indices.is_empty() {
            return None;
        }
        Some(SigTable {
            names: self.sig_names.clone(),
            locus: self.sig_indices.iter().map(|&i| i + 1).collect(),
            p_value: self.sig_p_vals.clone(),
            q_value: self.sig_q_vals.clone(),
            score: self.sig_corrs.clone(),
            extra,
        })
    }

    /// Table with the `G1P1/G0P0/G1P0/G0P1` columns of a binary phenotype.
    pub fn table_binary(&self, snps: &SnpMatrix, phen: &[f64]) -> Result<Option<SigTable>> {
        if self.sig_indices.is_empty() {
            return Ok(None);
        }
        let c = binary_counts(snps, phen, &self.sig_indices)?;
        Ok(self.table(SigExtra::Binary(c)))
    }

    /// Table with the contingency columns of a categorical phenotype.
    pub fn table_categorical(
        &self,
        snps: &SnpMatrix,
        level_of: &[Option<usize>],
        level_labels: &[String],
    ) -> Result<Option<SigTable>> {
        if self.sig_indices.is_empty() {
            return Ok(None);
        }
        let c = categorical_counts(snps, level_of, level_labels, &self.sig_indices)?;
        Ok(self.table(SigExtra::Categorical(c)))
    }
}
