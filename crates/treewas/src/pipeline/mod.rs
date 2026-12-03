//! End-to-end driver: port of the `treeWAS()` function (`treeWAS.R`).
//!
//! ```no_run
//! use treewas::pipeline::{treewas, Mode, TreeWasOptions};
//! use treewas::io::*;
//!
//! # fn main() -> treewas::Result<()> {
//! let snps = read_snp_matrix("snps.tsv", &SnpReadOptions::default())?;
//! let phen = read_phenotype("phen.tsv", &PhenotypeReadOptions::default())?;
//! let tree = read_tree("tree.nwk")?;
//! let opts = TreeWasOptions { mode: Mode::ReferenceR, seed: Some(1), ..Default::default() };
//! let res = treewas(snps, phen, tree, &opts)?;
//! for t in &res.tests {
//!     println!("{}: threshold {:.4}", t.test.name(), t.threshold);
//! }
//! # Ok(()) }
//! ```
//!
//! # Modes
//!
//! One pipeline, three implementation families ([`Mode`]): [`Mode::Native`]
//! (default) is the method of *reference R* implemented the natural Rust way,
//! [`Mode::ReferenceR`] is bit-reproducible against reference R (treeWAS +
//! phangorn with the patches of `validation/patches`), [`Mode::UpstreamR`]
//! additionally replays the bugs of the unpatched package.  The table on
//! [`Mode`] lists which component each mode uses.
//!
//! # Order of operations (as R)
//!
//! 1. tree: `reorder(pruningwise)`, `midpoint` if unrooted, label
//!    cross-checks, default node labels (`NODE_<id>`);
//! 2. removal of individuals with missing phenotype and of individuals that
//!    are `NA` at every locus (`drop.tip`), binary check, removal of loci that
//!    are entirely `NA` or (with `na_rm`) have more than `floor(3n/4)` `NA`s,
//!    row alignment to the tip order, negative branch lengths → 0;
//! 3. phenotype typing (binary / discrete / continuous / categorical) and
//!    numeric coding ([`TreeWasOptions::phen_transform`]);
//! 4. phenotype reconstruction (only if the simultaneous or subsequent test
//!    is requested) and the `n.subs` distribution from Fitch parsimony;
//! 5. null simulation ([`crate::simulate`]), NA masking, reconstruction and
//!    scores of real and simulated loci (streaming, see below), significance
//!    per test, result tables, combined loci, categorical pairwise tests.
//!
//! # Streaming design and intentional differences from R
//!
//! R materialises the simulated matrix (`n_snps_sim` loci × individuals),
//! removes duplicated columns, reconstructs and scores the unique columns.
//! Scores of duplicated columns are identical, so here every simulated locus
//! is processed one at a time (in parallel, per-thread workspaces): expand tips
//! → NA mask → terminal score; reconstruct → simultaneous and subsequent
//! scores.  Only the score vectors are kept (unless
//! [`TreeWasOptions::keep_simulated`]); memory is
//! `O(threads × nodes + loci)`.  Results are identical to R's (deduplication
//! is only an optimisation).
//!
//! R's `chunk.size` / `mem.lim` machinery splits the loci into chunks and
//! simulates each chunk separately (which changes the random draws per chunk)
//! purely to save memory.  It is **intentionally not ported**: the streaming
//! design makes it unnecessary and a single simulation is statistically the
//! cleaner null.
//!
//! The R quirks that matter for results are documented on the options and in
//! the sub-modules; [`Mode::UpstreamR`] reproduces upstream R in every place
//! where it was fixed.  [`treewas_with_simulation`] runs the downstream
//! computations of one mode on the simulated loci of another.

mod engine;
mod pairwise;
mod prepare;

use std::time::Instant;

use crate::asr::{
    Acctran, AsrMethod, AsrOptions, AsrType, ML_MAX_STATES, Polytomies, PolytomyMode, RecMatrix,
    SnpLevels, TieBreak, fitch_n_subs, n_subs_distribution, reconstruct_phenotype,
    reconstruct_phenotype_keep_parsimony_if_ml_impossible,
};
use crate::data::{Phenotype, SnpMatrix};
use crate::error::{Error, Result};
use crate::rstats::SumMode;
use crate::scores::{Edges, ScoreContext, ScoreOptions, Test};
use crate::significance::{
    BinaryCounts, NanPolicy, PValueKind, SigExtra, SigOptions, SigTable, binary_counts,
    categorical_counts, get_sig_snps, mc_resolution_warning,
};
use crate::simulate::{NSubs, NullSimulation, SimOptions};
use crate::tree::{Order, Tree};

use engine::{Job, JobInput, Recon, SimMask, TipSource, run};
use prepare::prepare;

pub use crate::significance::{By, Correction};
pub use pairwise::{PairResult, PairTestResult, PairwiseResult};

/// `phen.type` argument.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhenType {
    /// Discrete numeric phenotype (reconstructed as discrete states, scored as
    /// a rescaled number).
    Discrete,
    /// Continuous phenotype.
    Continuous,
    /// Unordered categories (chi-square based scores, pairwise post-hoc
    /// tests).
    Categorical,
}

/// Effective phenotype kind after type inference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhenKind {
    /// Exactly two distinct values.
    Binary,
    /// More than two values, `phen_type = Discrete`.
    Discrete,
    /// More than two numeric values (default), or `phen_type = Continuous`.
    Continuous,
    /// More than two categories.
    Categorical,
}

/// Implementation family (the compatibility design).
///
/// All three modes run **one** pipeline with the same statistical method;
/// they differ in a few swappable components (table in the crate README):
///
/// | component | `Native` | `ReferenceR` | `UpstreamR` |
/// |---|---|---|---|
/// | random draws | ChaCha8, independent per-locus streams, any `u64` seed, independent of thread count | R's Mersenne Twister stream, R's draw order and reseeding points (`i32` seed) | as `ReferenceR` |
/// | null simulation | [`crate::simulate::NullSimulation::plan_native`] | `NullSimulation::plan` | `plan` + R's invalid edge order |
/// | score sums | plain/double-double | R's 80-bit `colSums` emulated | as `ReferenceR` |
/// | p-values | Monte-Carlo `(1+#≥)/(n+1)` with tie tolerance | `1 - ecdf` | as `ReferenceR` |
/// | numeric phenotype > 2 levels | values as given | values as given | dense ranks (bug) |
/// | ambiguous ACCTRAN states | fixed rule | fixed rule | numeric real / logical simulated, asymmetric NA rule |
/// | polytomies | exact n-ary Fitch | exact n-ary Fitch | R's edge-pair traversal |
/// | NA mask for equal NA counts | intended | intended | R's scrambled pattern |
/// | categorical: constant locus, NaN null | score 0 / dropped | score 0 / dropped | error |
/// | categorical pairwise step | fixed (aligned, by locus position) | fixed | R's bugs |
/// | continuous reconstruction (`fastAnc`) | the same O(n) algorithm in all modes (equal to R to ~1e-12, not bit-identical) | | |
/// | ties in discrete ML reconstruction | first maximum in all modes (upstream R's random tie breaking is not replayed) | | |
///
/// *Reference R* is treeWAS + phangorn with the patches of
/// `validation/patches/` (every bug fixed here has a patch); *upstream R* is the
/// unpatched package.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Mode {
    /// The same method as reference R, implemented the natural Rust way
    /// (default).
    #[default]
    Native,
    /// Bit-reproducible against reference R for the same seed.
    ReferenceR,
    /// Additionally replays the bugs of upstream (unpatched) R.
    UpstreamR,
}

impl Mode {
    /// `true` for the two R-compatibility modes.
    pub fn is_r(self) -> bool {
        self != Mode::Native
    }
    /// `true` for [`Mode::UpstreamR`].
    pub fn is_upstream(self) -> bool {
        self == Mode::UpstreamR
    }
}

/// Transformation of a numeric phenotype before the analysis (the vignette's
/// `phen.cont.rank`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PhenTransform {
    /// Use the values as given.
    #[default]
    None,
    /// Replace by `rank(x, ties.method = "average")`.
    Rank,
}

/// Options of [`treewas`] (the arguments of R's `treeWAS()` that matter for
/// the computation; plotting, tree building and chunking are not ported).
#[derive(Clone, Debug)]
pub struct TreeWasOptions {
    /// Implementation family, see [`Mode`] (default [`Mode::Native`]).
    pub mode: Mode,
    /// `phen.type` (`None` = infer).
    pub phen_type: Option<PhenType>,
    /// Transformation of numeric phenotypes (default none).
    ///
    /// *Upstream R* always replaced numeric phenotypes with more than two
    /// levels by the dense ranks of their distinct values (a misplaced line;
    /// patch 0008 of the treeWAS series): [`Mode::UpstreamR`] does so too, on
    /// top of this transformation.
    pub phen_transform: PhenTransform,
    /// `n.subs`: distribution of substitutions per simulated locus
    /// ([`NSubs::from_counts`]: entry `i` = weight of `i + 1` substitutions),
    /// or an explicit Poisson mean ([`NSubs::Poisson`], not an R driver
    /// feature).  As in R's `treeWAS()`, a *single number* is a distribution
    /// with one class (every locus gets exactly one substitution; the value
    /// is irrelevant).  `None`: computed from Fitch parsimony of the real loci.
    pub n_subs: Option<NSubs>,
    /// `n.snps.sim`: number of simulated loci (`None` = 10 × the number of
    /// loci after cleaning).  A value that equals the *input* number of loci
    /// or an integer multiple 2..=200 of it is rescaled to the same multiple
    /// of the cleaned number, as R does.
    pub n_snps_sim: Option<usize>,
    /// `test`: tests to run (default all three).
    pub tests: Vec<Test>,
    /// `correct.prop`.
    pub correct_prop: bool,
    /// `snps.reconstruction` (`"parsimony"` = ACCTRAN, `"ML"`).
    pub snps_reconstruction: AsrType,
    /// `snps.sim.reconstruction`.
    pub snps_sim_reconstruction: AsrType,
    /// `phen.reconstruction`.
    pub phen_reconstruction: AsrType,
    /// `na.rm`: remove loci with more than 75 % missing values.
    pub na_rm: bool,
    /// `p.value`.
    pub p_value: f64,
    /// `p.value.correct`.
    pub p_value_correct: Correction,
    /// `p.value.by`.
    pub p_value_by: By,
    /// `seed`.  `None`: a seed is drawn and reported in
    /// [`TreeWasResult::seed`], so the run can be reproduced.  `Native`
    /// accepts any `u64`; the R modes need a value that fits an `i32`.
    pub seed: Option<u64>,
    /// Run the pairwise post-hoc tests for categorical phenotypes.
    pub pairwise: bool,
    /// Also return the simulated tip matrix and reconstructions (memory
    /// `O(n_snps_sim × nodes)`; for tests and debugging).
    pub keep_simulated: bool,
    /// Also return the reconstruction of the real loci.
    pub keep_reconstruction: bool,
    /// Keep the null scores of the pairwise tests in the result.
    pub keep_pairwise_null: bool,
    /// Accumulation mode of the score sums.  `None`: [`SumMode::Fast`] in
    /// `Native`, [`SumMode::R80`] (R's 80-bit `colSums`, bit-exact but slower)
    /// in the R modes.
    pub sum_mode: Option<SumMode>,
    /// Number of worker threads, at least 1 (`None` = rayon's default / global
    /// pool; `Some(0)` is an error).
    pub threads: Option<usize>,
    /// Further simulation options, including [`SimOptions::poly_threshold`]
    /// (default `0.01`; the edge order of `UpstreamR` overrides).
    pub sim: SimOptions,
}

impl Default for TreeWasOptions {
    fn default() -> Self {
        TreeWasOptions {
            mode: Mode::Native,
            phen_type: None,
            phen_transform: PhenTransform::None,
            n_subs: None,
            n_snps_sim: None,
            tests: Test::ALL.to_vec(),
            correct_prop: false,
            snps_reconstruction: AsrType::Parsimony,
            snps_sim_reconstruction: AsrType::Parsimony,
            phen_reconstruction: AsrType::Parsimony,
            na_rm: true,
            p_value: 0.01,
            p_value_correct: Correction::Bonferroni,
            p_value_by: By::Count,
            seed: None,
            pairwise: true,
            keep_simulated: false,
            keep_reconstruction: false,
            keep_pairwise_null: false,
            sum_mode: None,
            threads: None,
            sim: SimOptions::default(),
        }
    }
}

/// An individual removed during cleaning.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedIndividual {
    /// Individual id.
    pub id: String,
    /// `missing_phenotype` or `all_na_genotype_row`.
    pub reason: String,
}

/// A locus removed during cleaning.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedLocus {
    /// Locus name.
    pub id: String,
    /// Number of `NA`s.
    pub n_na: usize,
    /// `all_na` or `gt_75pct_na`.
    pub reason: String,
}

/// The reconstructed phenotype.
#[derive(Clone, Debug)]
pub struct PhenRec {
    /// Value at every node (tips first; `NaN` = ambiguous).
    pub values: Vec<f64>,
    /// Node labels (tip labels, then internal node labels).
    pub node_names: Vec<String>,
    /// Reconstruction type actually used.
    pub used_type: AsrType,
    /// Method actually used.
    pub used_method: AsrMethod,
}

/// Result of one test (`results$terminal` etc. in R).
#[derive(Clone, Debug)]
pub struct TestResult {
    /// The test.
    pub test: Test,
    /// `corr.dat`: score of every locus.
    pub corr_dat: Vec<f64>,
    /// `corr.sim`: score of every simulated locus.
    pub corr_sim: Vec<f64>,
    /// `p.vals` of every locus.
    pub p_vals: Vec<f64>,
    /// Adjusted q-values of every locus (`Some` for [`Correction::Bh`] and
    /// [`Correction::By`], `None` otherwise).
    pub q_vals: Option<Vec<f64>>,
    /// `sig.thresh`.
    pub threshold: f64,
    /// `min.p.value`.
    pub min_p: f64,
    /// Number of `NaN` null scores that were dropped (see
    /// [`NanPolicy`]).
    pub n_nan_sim: usize,
    /// The table of significant loci (`None` = "No significant SNPs
    /// found.").
    pub sig: Option<SigTable>,
}

/// Wall-clock timings (seconds).
#[derive(Clone, Debug, Default)]
pub struct Timings {
    /// Preparation/cleaning.
    pub prepare: f64,
    /// Phenotype reconstruction and `n.subs`.
    pub n_subs: f64,
    /// Simulation plan (sequential, RNG).
    pub plan: f64,
    /// Real loci: reconstruction and scores.
    pub real: f64,
    /// Simulated loci: expansion, reconstruction and scores.
    pub null: f64,
    /// Thresholds, p-values, tables.
    pub significance: f64,
    /// Pairwise tests.
    pub pairwise: f64,
    /// Total.
    pub total: f64,
}

/// Result of [`treewas`] (plain data).
#[derive(Clone, Debug)]
pub struct TreeWasResult {
    /// Effective phenotype kind.
    pub phen_kind: PhenKind,
    /// `phen.type` as left by the driver (it may have been set to
    /// categorical automatically).
    pub phen_type: Option<PhenType>,
    /// The processed tree (individuals removed, negative lengths zeroed,
    /// pruningwise order, node labels).
    pub tree: Tree,
    /// Cleaned genotypes (rows in tree tip order).
    pub snps: SnpMatrix,
    /// Numeric phenotype as used by the tests (tip order).
    pub phen: Vec<f64>,
    /// Reconstructed phenotype (if a reconstruction-based test ran).
    pub phen_rec: Option<PhenRec>,
    /// The `n.subs` distribution used for the simulation.
    pub n_subs: NSubs,
    /// Fitch score of every real locus (if `n_subs` was computed).
    pub fitch_counts: Option<Vec<u32>>,
    /// Number of simulated loci.
    pub n_snps_sim: usize,
    /// Results per test, in the order of [`TreeWasOptions::tests`].
    pub tests: Vec<TestResult>,
    /// `treeWAS.combined`: sorted names of the loci significant in at least
    /// one test.
    pub combined: Vec<String>,
    /// Categorical pairwise post-hoc tests.
    pub pairwise: Option<PairwiseResult>,
    /// Removed individuals.
    pub removed_individuals: Vec<RemovedIndividual>,
    /// Removed loci.
    pub removed_loci: Vec<RemovedLocus>,
    /// R-style warnings.
    pub warnings: Vec<String>,
    /// R-style notices (`cat()` output).
    pub notices: Vec<String>,
    /// Reconstruction of the real loci (`keep_reconstruction`).
    pub snps_rec: Option<RecMatrix>,
    /// Simulated tip genotypes (`keep_simulated`).
    pub snps_sim: Option<SnpMatrix>,
    /// Reconstruction of the simulated loci (`keep_simulated`).
    pub snps_sim_rec: Option<RecMatrix>,
    /// The simulation plan (edges hit per locus etc.).
    pub simulation: NullSimulation,
    /// The seed actually used (the given one, or the one drawn when none was
    /// given): rerunning with it reproduces the run.
    pub seed: u64,
    /// The mode the run used.
    pub mode: Mode,
    /// Timings.
    pub timings: Timings,
}

/// One row of the combined table (see [`TreeWasResult::combined_table`]).
#[derive(Clone, Debug)]
pub struct CombinedTable {
    /// Locus names.
    pub names: Vec<String>,
    /// 1-based locus positions.
    pub locus: Vec<usize>,
    /// Scores per test (`NaN` if the locus is not significant for the test
    /// or the test was not run), indexed like [`TreeWasResult::tests`].
    pub score: Vec<Vec<f64>>,
    /// p-values per test (same convention).
    pub p_value: Vec<Vec<f64>>,
    /// Adjusted q-values per test (`Some` for [`Correction::Bh`] and
    /// [`Correction::By`], same convention).
    pub q_value: Option<Vec<Vec<f64>>>,
    /// `G1P1/G0P0/G1P0/G0P1` for binary phenotypes.
    pub counts: Option<Vec<BinaryCounts>>,
}

impl TreeWasResult {
    /// The table of `write.treeWAS`: all loci significant in any test with
    /// their scores and p-values per test and (binary phenotypes) the
    /// contingency counts, ordered by locus position.
    pub fn combined_table(&self) -> Result<CombinedTable> {
        let mut loci: Vec<usize> = self
            .combined
            .iter()
            .filter_map(|n| self.snps.col_names().iter().position(|c| c == n))
            .collect();
        loci.sort_unstable();
        let names: Vec<String> = loci
            .iter()
            .map(|&j| self.snps.col_names()[j].clone())
            .collect();
        let mut score = vec![vec![f64::NAN; loci.len()]; self.tests.len()];
        let mut p_value = score.clone();
        let has_q = self.tests.iter().any(|t| t.q_vals.is_some());
        let mut q_value = has_q.then(|| vec![vec![f64::NAN; loci.len()]; self.tests.len()]);
        for (ti, t) in self.tests.iter().enumerate() {
            if let Some(s) = &t.sig {
                for (k, &l) in s.locus.iter().enumerate() {
                    if let Some(row) = loci.iter().position(|&x| x + 1 == l) {
                        score[ti][row] = s.score[k];
                        p_value[ti][row] = s.p_value[k];
                        if let (Some(qv), Some(sq)) = (q_value.as_mut(), s.q_value.as_ref()) {
                            qv[ti][row] = sq[k];
                        }
                    }
                }
            }
        }
        let counts = if self.phen_kind == PhenKind::Binary && !loci.is_empty() {
            Some(binary_counts(&self.snps, &self.phen, &loci)?)
        } else {
            None
        };
        Ok(CombinedTable {
            names,
            locus: loci.iter().map(|&j| j + 1).collect(),
            score,
            p_value,
            q_value,
            counts,
        })
    }
}

fn secs(t: Instant) -> f64 {
    t.elapsed().as_secs_f64()
}

/// Count analysed polymorphic real loci whose minor-allele count is strictly
/// below `n_tips * poly_threshold` (`1 <= min(n0, n1) < ceil(n_min)`).
/// Monomorphic loci (`min == 0`) are excluded because lowering `poly_threshold`
/// never admits monomorphic null loci.  Skipped completely when `n_min <= 1.0`.
fn count_low_maf_loci(snps: &SnpMatrix, n_tips: usize, poly_threshold: f64) -> usize {
    use rayon::prelude::*;
    let n_min = n_tips as f64 * poly_threshold;
    if n_min <= 1.0 {
        return 0;
    }
    let min_count = n_min.ceil() as usize;
    (0..snps.n_cols())
        .into_par_iter()
        .filter(|&j| {
            let mut c0 = 0usize;
            let mut c1 = 0usize;
            for &v in snps.col(j) {
                match v {
                    0 => c0 += 1,
                    1 => c1 += 1,
                    _ => continue,
                }
                if c0 >= min_count && c1 >= min_count {
                    return false;
                }
            }
            let mac = c0.min(c1);
            mac > 0 && mac < min_count
        })
        .count()
}

/// Port of `treeWAS(snps, phen, tree, ...)` for a user-supplied tree.
///
/// `snps` has the individuals as rows (names = individual ids), `phen` is
/// named by the same ids, `tree` is a rooted or unrooted phylogeny whose tip
/// labels are the individual ids.  See the [module docs](self) for what is
/// done and [`TreeWasOptions`] for the switches.
///
/// R's genotype conversion branch for logical/character input is the
/// caller's job: the readers in [`crate::io`] produce `0/1/NA` (the numeric
/// case of R).
pub fn treewas(
    snps: SnpMatrix,
    phen: Phenotype,
    tree: Tree,
    opts: &TreeWasOptions,
) -> Result<TreeWasResult> {
    run_in_pool(snps, phen, tree, opts, None)
}

/// [`treewas`] with a given null simulation instead of drawing one (the
/// `n_snps_sim`, `n_subs` and `seed` options are then not used for the
/// simulation).  Lets a test feed the draws of one generator (e.g.
/// [`Mode::ReferenceR`]'s) through another mode's downstream computations.
/// The plan must have been made for this tree (after the driver's cleaning,
/// i.e. the same individuals).
pub fn treewas_with_simulation(
    snps: SnpMatrix,
    phen: Phenotype,
    tree: Tree,
    opts: &TreeWasOptions,
    simulation: NullSimulation,
) -> Result<TreeWasResult> {
    run_in_pool(snps, phen, tree, opts, Some(simulation))
}

fn run_in_pool(
    snps: SnpMatrix,
    phen: Phenotype,
    tree: Tree,
    opts: &TreeWasOptions,
    injected: Option<NullSimulation>,
) -> Result<TreeWasResult> {
    match opts.threads {
        Some(0) => Err(Error::InvalidArgument(
            "threads must be at least 1 (use None for all cores)".into(),
        )),
        Some(n) => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .map_err(|e| Error::InvalidArgument(format!("cannot build thread pool: {e}")))?;
            pool.install(|| treewas_impl(snps, phen, tree, opts, injected))
        }
        None => treewas_impl(snps, phen, tree, opts, injected),
    }
}

fn treewas_impl(
    snps_in: SnpMatrix,
    phen_in: Phenotype,
    tree_in: Tree,
    opts: &TreeWasOptions,
    injected: Option<NullSimulation>,
) -> Result<TreeWasResult> {
    let t_start = Instant::now();
    let up = opts.mode.is_upstream();
    // seed: Native any u64, the R modes an i32; none given -> draw and report
    let seed_used: u64 = match opts.seed {
        Some(s) => s,
        None => crate::simulate::draw_seed(opts.mode.is_r()),
    };
    if opts.mode.is_r() && seed_used > i32::MAX as u64 {
        return Err(Error::InvalidArgument(format!(
            "the R modes need a seed that fits an i32 (<= {}), got {seed_used}",
            i32::MAX
        )));
    }
    let mut timings = Timings::default();
    // ---- arguments
    let mut tests: Vec<Test> = Vec::new();
    for &t in &opts.tests {
        if !tests.contains(&t) {
            tests.push(t);
        }
    }
    if tests.is_empty() {
        return Err(Error::InvalidArgument("no test requested".into()));
    }
    if !(opts.p_value > 0.0 && opts.p_value < 1.0) {
        return Err(Error::InvalidArgument("p_value must be in (0, 1)".into()));
    }
    crate::simulate::validate_poly_threshold(opts.sim.poly_threshold)?;
    let need_rec = tests.iter().any(|t| t.uses_reconstruction());

    // ---- 0) input
    let t0 = Instant::now();
    log::info!(
        "preparing {} individuals x {} loci",
        snps_in.n_rows(),
        snps_in.n_cols()
    );
    let mut prep = prepare(snps_in, phen_in, &tree_in, opts)?;
    timings.prepare = secs(t0);
    let mut warnings = std::mem::take(&mut prep.warnings);
    let mut notices = std::mem::take(&mut prep.notices);
    let mode = if up {
        PolytomyMode::StrictR
    } else {
        PolytomyMode::Exact
    };
    log::info!(
        "{} individuals, {} loci after cleaning; phenotype: {:?}",
        prep.snps.n_rows(),
        prep.snps.n_cols(),
        prep.kind
    );

    // upstream R: phangorn's ptree() fails (ACCTRAN of the SNPs has no fallback) on a tree with
    // exactly one edge leading to an internal node
    if up
        && need_rec
        && opts.snps_reconstruction == AsrType::Parsimony
        && crate::asr::parsimony::r_acctran_fails(&prep.tree)
    {
        return Err(Error::InvalidTree(
            "upstream R: phangorn::pace(type = \"ACCTRAN\") fails (\"Not a matrix\") on a tree \
             with exactly one edge to an internal node"
                .into(),
        ));
    }

    // ---- phenotype reconstruction
    let t0 = Instant::now();
    let phen_rec = if need_rec {
        // Native keeps parsimony where R's switch to ML is impossible (> 200 states)
        let mode_is_native = opts.mode == Mode::Native;
        let asr_opts = AsrOptions {
            polytomies: mode,
            tie: TieBreak::First,
        };
        let r = if mode_is_native {
            reconstruct_phenotype_keep_parsimony_if_ml_impossible(
                &prep.phen_num,
                &prep.tree,
                opts.phen_reconstruction,
                prep.rec_method,
                asr_opts,
            )?
        } else {
            reconstruct_phenotype(
                &prep.phen_num,
                &prep.tree,
                opts.phen_reconstruction,
                prep.rec_method,
                asr_opts,
            )?
        };
        if mode_is_native
            && opts.phen_reconstruction == AsrType::Parsimony
            && r.used_type == AsrType::Parsimony
            && prep.rec_method == AsrMethod::Discrete
            && r.n_levels > ML_MAX_STATES
            && r.n_levels as f64 / prep.phen_num.len() as f64 > 0.75
        {
            notices.push(format!(
                "The phenotype has {} distinct values (> 75 % unique and more than {ML_MAX_STATES}): \
                 R would switch to ML reconstruction, which supports at most {ML_MAX_STATES} states, \
                 so parsimony was kept. Consider phen_type = continuous.",
                r.n_levels
            ));
        }
        if r.used_type != opts.phen_reconstruction {
            notices.push(match r.used_type {
                AsrType::Ml => "Reconstruction type changed to 'ML' for the phenotype (continuous \
                                variable or more than 75 % unique values)."
                    .to_string(),
                AsrType::Parsimony => "Reconstruction type changed to 'parsimony'.".to_string(),
            });
        }
        let mut names = prep.tree.tip_label.clone();
        names.extend(prep.tree.node_label.clone().unwrap_or_default());
        Some(PhenRec {
            values: r.values,
            node_names: names,
            used_type: r.used_type,
            used_method: r.used_method,
        })
    } else {
        None
    };

    // ---- n.subs
    let (n_subs, fitch_counts) = match &opts.n_subs {
        Some(ns) => (ns.clone(), None),
        None => {
            let counts = fitch_n_subs(&prep.snps, &prep.tree, Polytomies::Exact)?;
            let dist = n_subs_distribution(&counts)?;
            (
                NSubs::from_counts(dist.iter().map(|&c| c as f64).collect()),
                Some(counts),
            )
        }
    };
    timings.n_subs = secs(t0);

    // ---- n.snps.sim
    let n_clean = prep.snps.n_cols();
    let n_sim = match opts.n_snps_sim {
        None => n_clean * 10,
        Some(v) => {
            let n_in = prep.n_input_loci;
            if n_in != n_clean && v == n_in {
                notices.push(format!(
                    "Note: Updating n.snps.sim to match the number of loci after data cleaning. \
                     Input: {v} --> Updated: {n_clean}"
                ));
                n_clean
            } else if n_in != n_clean {
                match (2..=200usize).find(|nx| n_in * nx == v) {
                    Some(nx) => {
                        notices.push(format!(
                            "Note: Updating n.snps.sim to match {nx}x the number of loci after \
                             data cleaning. Input: {v} --> Updated: {}",
                            n_clean * nx
                        ));
                        n_clean * nx
                    }
                    None => v,
                }
            } else {
                v
            }
        }
    };
    if n_sim == 0 {
        return Err(Error::InvalidArgument("n_snps_sim must be positive".into()));
    }
    if n_sim > crate::simulate::MAX_SIM_LOCI {
        return Err(Error::InvalidArgument(format!(
            "n_snps_sim = {n_sim} is too large (limit {})",
            crate::simulate::MAX_SIM_LOCI
        )));
    }

    // ---- 1) null simulation plan
    let t0 = Instant::now();
    if injected.is_none() {
        let p = opts.sim.poly_threshold;
        if opts.mode.is_r() && p != SimOptions::default().poly_threshold {
            notices.push(format!(
                "Note: poly_threshold = {p} deviates from R's treeWAS(), which hardcodes \
                 polyThres = {} in snp.sim().",
                SimOptions::default().poly_threshold
            ));
        }
        let n_low_maf = count_low_maf_loci(&prep.snps, prep.tree.n_tips, p);
        if n_low_maf > 0 {
            let n_min = prep.tree.n_tips as f64 * p;
            warnings.push(format!(
                "{n_low_maf} of {n_clean} analysed real loci have minor-allele count < {} \
                 (n_tips * poly_threshold = {n_min:.2}), below the null simulation's polymorphism \
                 threshold (poly_threshold = {p}); the null may not match rare variants. \
                 Consider lowering --poly-threshold.",
                n_min.ceil() as usize
            ));
        }
    }
    log::info!("planning the simulation of {n_sim} null loci");
    let sim_opts = SimOptions {
        strict_r_edge_order: up || opts.sim.strict_r_edge_order,
        ..opts.sim
    };
    let sim = match injected {
        Some(sim) => {
            if sim.n_tips() != prep.tree.n_tips {
                return Err(Error::InvalidArgument(
                    "the supplied simulation was made for a different number of individuals".into(),
                ));
            }
            sim
        }
        None if opts.mode.is_r() => NullSimulation::plan(
            &prep.tree,
            n_sim,
            &n_subs,
            Some(seed_used as i32),
            &sim_opts,
        )?,
        None => NullSimulation::plan_native(&prep.tree, n_sim, &n_subs, seed_used, &sim_opts)?,
    };
    let n_sim = sim.n_snps();
    timings.plan = secs(t0);

    // ---- scoring contexts
    let sum_mode = opts.sum_mode.unwrap_or(if opts.mode.is_r() {
        SumMode::R80
    } else {
        SumMode::Fast
    });
    let ctg = prep.phen_type_var == Some(PhenType::Categorical);
    let score_opts = ScoreOptions {
        correct_prop: opts.correct_prop,
        categorical: ctg,
        sum_mode,
        strict_r: up,
    };
    let edges = Edges::from_tree(&prep.tree)?;
    let rec_values: Option<&[f64]> = phen_rec.as_ref().map(|r| r.values.as_slice());
    let mut jobs: Vec<Job> = Vec::new();
    for &t in &tests {
        jobs.push(match t {
            Test::Terminal => Job {
                ctx: ScoreContext::new(t, &prep.phen_num, None, score_opts)?,
                input: JobInput::Tips { rows: None },
            },
            _ => Job {
                ctx: ScoreContext::new(
                    t,
                    rec_values.ok_or_else(|| {
                        Error::InvalidArgument("missing phenotype reconstruction".into())
                    })?,
                    Some(&edges),
                    score_opts,
                )?,
                input: JobInput::Nodes,
            },
        });
    }

    // ---- 2) real loci
    let t0 = Instant::now();
    let real_levels = SnpLevels::from_matrix(&prep.snps);
    // fixed R (default): one consistent ambiguity rule for real and simulated
    // loci; strict R: numeric real / logical simulated matrix, raw state column
    let acctran = |levels: SnpLevels, logical: bool| -> Result<Acctran> {
        let k = Acctran::new(&prep.tree, levels, mode)?;
        Ok(if up {
            k.logical_output(logical)
        } else {
            k.fixed_ambiguity(true)
        })
    };
    let recon_real = if need_rec {
        Some(match opts.snps_reconstruction {
            AsrType::Parsimony => Recon::Acctran(acctran(real_levels, false)?),
            AsrType::Ml => Recon::Ml(real_levels),
        })
    } else {
        None
    };
    log::info!("scoring {} real loci", n_clean);
    let real = run(
        &prep.tree,
        &TipSource::Real(&prep.snps),
        n_clean,
        &jobs,
        recon_real.as_ref(),
        false,
        opts.keep_reconstruction,
        "real loci",
    )?;
    timings.real = secs(t0);
    if up && ctg && real.scores.iter().flatten().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "chisq.test: 'x' and 'y' must have at least 2 levels (a locus is monomorphic); \
             upstream R stops here"
                .into(),
        ));
    }
    let snps_rec = real.rec.map(|data| RecMatrix {
        n_nodes: prep.tree.n_nodes(),
        n_cols: n_clean,
        data,
    });

    // ---- 3) simulated loci
    let t0 = Instant::now();
    let mask = SimMask::new(&prep.snps, up);
    let sim_levels = SnpLevels {
        has0: true,
        has1: true,
        has_na: mask.sim_has_na(&prep.snps, n_sim),
    };
    let recon_sim = if need_rec {
        Some(match opts.snps_sim_reconstruction {
            AsrType::Parsimony => Recon::Acctran(acctran(sim_levels, true)?),
            AsrType::Ml => Recon::Ml(sim_levels),
        })
    } else {
        None
    };
    log::info!("scoring {n_sim} simulated loci");
    let nulls = run(
        &prep.tree,
        &TipSource::Sim {
            sim: &sim,
            mask: &mask,
        },
        n_sim,
        &jobs,
        recon_sim.as_ref(),
        opts.keep_simulated,
        opts.keep_simulated,
        "simulated loci",
    )?;
    timings.null = secs(t0);
    if up && ctg && nulls.scores.iter().flatten().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "chisq.test: 'x' and 'y' must have at least 2 levels (a simulated locus is \
             monomorphic); upstream R stops here"
                .into(),
        ));
    }
    let (snps_sim, snps_sim_rec) = if opts.keep_simulated {
        let cols: Vec<String> = (1..=n_sim).map(|i| i.to_string()).collect();
        let m = match nulls.tips {
            Some(d) => Some(SnpMatrix::new(prep.tree.tip_label.clone(), cols, d)?),
            None => None,
        };
        let r = nulls.rec.map(|data| RecMatrix {
            n_nodes: prep.tree.n_nodes(),
            n_cols: n_sim,
            data,
        });
        (m, r)
    } else {
        (None, None)
    };

    // ---- 4) significance per test
    let t0 = Instant::now();
    let sig_opts = SigOptions {
        p_value: opts.p_value,
        correction: opts.p_value_correct,
        by: opts.p_value_by,
        n_tests: 1,
        nan_policy: if up {
            NanPolicy::Error
        } else {
            NanPolicy::Drop
        },
        pvalue: if opts.mode == Mode::Native {
            PValueKind::MonteCarlo
        } else {
            PValueKind::R
        },
    };
    let input_levels = prep.phen_input.levels();
    // phenotype of the rows of the contingency table (categorical): tree
    // aligned (default) or input order as in R (strict, if sizes agree)
    let cat_rows: Vec<Option<usize>> = if up && prep.phen_input.len() == prep.snps.n_rows() {
        (0..prep.phen_input.len())
            .map(|i| {
                prep.phen_input
                    .raw(i)
                    .and_then(|r| input_levels.iter().position(|l| l == r))
            })
            .collect()
    } else {
        (0..prep.phen_aligned.len())
            .map(|i| {
                prep.phen_aligned
                    .raw(i)
                    .and_then(|r| input_levels.iter().position(|l| l == r))
            })
            .collect()
    };
    if opts.mode.is_r() && opts.p_value_correct.is_step_up_fdr() {
        notices.push(format!(
            "p_value_correct = '{}' is a treewas-rs extension (not an R treeWAS option); \
             applying step-up FDR to the R-mode (1 - ecdf) p-values.",
            opts.p_value_correct.as_str()
        ));
    }
    if opts.p_value_correct.is_step_up_fdr() && opts.p_value_by == By::Density {
        notices.push(format!(
            "p_value_by = 'density' is ignored for p_value_correct = '{}' \
             (significance is determined directly from the per-locus p-values).",
            opts.p_value_correct.as_str()
        ));
    }
    let names: Vec<String> = prep.snps.col_names().to_vec();
    let mut results: Vec<TestResult> = Vec::new();
    let mut mc_warnings: Vec<(&'static str, String)> = Vec::new();
    for (ti, &t) in tests.iter().enumerate() {
        let corr_dat = real.scores[ti].clone();
        let corr_sim = nulls.scores[ti].clone();
        let r = get_sig_snps(&corr_dat, &corr_sim, &names, &sig_opts)?;
        let table = if r.sig_indices.is_empty() {
            None
        } else {
            match prep.kind {
                PhenKind::Binary => r.table_binary(&prep.snps, &prep.phen_num)?,
                _ if ctg => {
                    let c =
                        categorical_counts(&prep.snps, &cat_rows, &input_levels, &r.sig_indices)?;
                    r.table(SigExtra::Categorical(c))
                }
                _ => r.table(SigExtra::None),
            }
        };
        if r.n_nan_sim > 0 {
            warnings.push(format!(
                "{}: {} NaN null score(s) were dropped",
                t.name(),
                r.n_nan_sim
            ));
        }
        let n_null = corr_sim.len() - r.n_nan_sim;
        let m_hyp = if sig_opts.correction.is_step_up_fdr() {
            (corr_dat.len() - r.n_nan_dat) * sig_opts.n_tests.max(1)
        } else {
            corr_dat.len() * sig_opts.n_tests.max(1)
        };
        if let Some(w) = mc_resolution_warning(
            sig_opts.correction,
            sig_opts.pvalue,
            sig_opts.p_value,
            m_hyp,
            n_null,
        ) {
            mc_warnings.push((t.name(), w));
        }
        results.push(TestResult {
            test: t,
            corr_dat,
            corr_sim,
            p_vals: r.p_vals,
            q_vals: r.q_vals,
            threshold: r.threshold,
            min_p: r.min_p,
            n_nan_sim: r.n_nan_sim,
            sig: table,
        });
    }
    if !mc_warnings.is_empty() {
        let first = &mc_warnings[0].1;
        if mc_warnings.len() == tests.len() && mc_warnings.iter().all(|(_, w)| w == first) {
            warnings.push(first.clone());
        } else {
            for (name, w) in mc_warnings {
                warnings.push(format!("{name}: {w}"));
            }
        }
    }
    let mut combined: Vec<String> = results
        .iter()
        .filter_map(|r| r.sig.as_ref())
        .flat_map(|s| s.names.iter().cloned())
        .collect();
    combined.sort();
    combined.dedup();
    timings.significance = secs(t0);

    // ---- 5) pairwise tests (categorical)
    let t0 = Instant::now();
    let pairwise = if ctg && opts.pairwise {
        log::info!("running pairwise tests");
        pairwise::run_pairwise(
            &pairwise::PairwiseInput {
                prep: &prep,
                tree: &prep.tree,
                edges: &edges,
                phen_rec: rec_values,
                tests: &tests,
                combined: &combined,
                snps: &prep.snps,
                sim: &sim,
                mask: &mask,
                recon_real: recon_real.as_ref(),
                recon_sim: recon_sim.as_ref(),
                sig: sig_opts,
                sum_mode,
                strict: up,
                keep_null: opts.keep_pairwise_null,
            },
            &mut warnings,
        )?
    } else {
        None
    };
    timings.pairwise = secs(t0);

    // ---- result
    let mut tree = prep.tree.clone();
    tree.reorder(Order::Pruningwise)?;
    timings.total = secs(t_start);
    Ok(TreeWasResult {
        phen_kind: prep.kind,
        phen_type: prep.phen_type_var,
        tree,
        snps: prep.snps,
        phen: prep.phen_num,
        phen_rec,
        n_subs,
        fitch_counts,
        n_snps_sim: n_sim,
        tests: results,
        combined,
        pairwise,
        removed_individuals: prep.removed_individuals,
        removed_loci: prep.removed_loci,
        warnings,
        notices,
        snps_rec,
        snps_sim,
        snps_sim_rec,
        simulation: sim,
        seed: seed_used,
        mode: opts.mode,
        timings,
    })
}
