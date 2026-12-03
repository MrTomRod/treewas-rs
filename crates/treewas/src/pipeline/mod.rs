//! End-to-end driver: port of the `treeWAS()` function (`treeWAS.R`).
//!
//! ```no_run
//! use treewas::pipeline::{treewas, TreeWasOptions};
//! use treewas::io::*;
//!
//! # fn main() -> treewas::Result<()> {
//! let snps = read_snp_matrix("snps.tsv", &SnpReadOptions::default())?;
//! let phen = read_phenotype("phen.tsv", &PhenotypeReadOptions::default())?;
//! let tree = read_tree("tree.nwk")?;
//! let opts = TreeWasOptions { seed: Some(1), ..Default::default() };
//! let res = treewas(snps, phen, tree, &opts)?;
//! for t in &res.tests {
//!     println!("{}: threshold {:.4}", t.test.name(), t.threshold);
//! }
//! # Ok(()) }
//! ```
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
//!    numeric coding ([`TreeWasOptions::keep_numeric_phen_values`]);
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
//! the sub-modules; see [`TreeWasOptions::strict_r`] for the switch that
//! reproduces R in every place where R's behaviour was fixed.

mod engine;
mod pairwise;
mod prepare;

use std::time::Instant;

use crate::asr::{
    Acctran, AsrMethod, AsrOptions, AsrType, Polytomies, PolytomyMode, RecMatrix, SnpLevels,
    TieBreak, fitch_n_subs, n_subs_distribution, reconstruct_phenotype,
};
use crate::data::{Phenotype, SnpMatrix};
use crate::error::{Error, Result};
use crate::rstats::SumMode;
use crate::scores::{Edges, ScoreContext, ScoreOptions, Test};
use crate::significance::{
    BinaryCounts, NanPolicy, SigExtra, SigOptions, SigTable, binary_counts, categorical_counts,
    get_sig_snps,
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

/// Options of [`treewas`] (the arguments of R's `treeWAS()` that matter for
/// the computation; plotting, tree building and chunking are not ported).
#[derive(Clone, Debug)]
pub struct TreeWasOptions {
    /// `phen.type` (`None` = infer).
    pub phen_type: Option<PhenType>,
    /// `n.subs`: distribution (or Poisson mean) of substitutions per
    /// simulated locus.  `None`: computed from Fitch parsimony of the real
    /// loci.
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
    /// `seed` (`None` = a random seed is drawn; no R parity then).
    pub seed: Option<i32>,
    /// Reproduce upstream R wherever the default behaviour deliberately differs
    /// (bugs fixed): ambiguous ACCTRAN states (see below), R's edge order in the simulation, R's scrambled NA mask
    /// for equal NA counts, ACCTRAN's edge-pair traversal on multifurcating
    /// trees, errors on `NaN` null scores and monomorphic categorical loci,
    /// and the pairwise step's use of locus names as indices and of the
    /// input-order phenotype.
    ///
    /// **Ambiguous reconstructed states (fixed R).**  Upstream R reconstructs real
    /// and simulated loci inconsistently: the real matrix is numeric, so
    /// ambiguous nodes keep fractional values, but the simulated matrix is
    /// logical and `as.logical` turns every fractional value into 1; and with
    /// missing data (a third state) the node value, the raw "state 1" column of
    /// the normalised state set, is asymmetric (`{1,NA}`→1/2, `{0,NA}`→0,
    /// `{0,1,NA}`→1/3).  By default the *fixed* rule is used for real and
    /// simulated loci alike: the weight of state 1 among the non-missing states
    /// (`{0,1}`→1/2, `{1,NA}`→1, `{0,NA}`→0, `{0,1,NA}`→1/2, `{NA}`→`NA`), no
    /// coercion (see `validation/patches/0001-consistent-ambiguous-asr.patch`).
    /// Without missing data the only change is that simulated loci keep
    /// `1/2` where upstream has 1.  `strict_r` restores upstream exactly.  R's random `multi2di` inside the Fitch score
    /// cannot be replayed from the pipeline: supply [`Self::n_subs`] for
    /// multifurcating trees.
    pub strict_r: bool,
    /// *Strict mode only* (no effect unless [`Self::strict_r`]): emulate R's
    /// handling of logical or character genotype input, which the driver
    /// converts to a logical matrix, so that the real loci are coerced like the
    /// simulated ones (`as.logical` turns ambiguous ACCTRAN states into 1).  The
    /// readers of [`crate::io`] produce numbers (R's numeric case), hence the
    /// default `false`.
    pub logical_input: bool,
    /// Keep the actual numeric phenotype values for phenotypes with more than
    /// two levels.
    ///
    /// **R quirk (default `false` = reproduce R):** due to a misplaced brace
    /// R replaces *every* numeric phenotype with more than two distinct
    /// values by its factor codes (`as.numeric(as.factor(.))`), i.e. by the
    /// ranks of the distinct values; a continuous phenotype is analysed
    /// (reconstructed and scored) as ranks.
    pub keep_numeric_phen_values: bool,
    /// Run the pairwise post-hoc tests for categorical phenotypes.
    pub pairwise: bool,
    /// Also return the simulated tip matrix and reconstructions (memory
    /// `O(n_snps_sim × nodes)`; for tests and debugging).
    pub keep_simulated: bool,
    /// Also return the reconstruction of the real loci.
    pub keep_reconstruction: bool,
    /// Keep the null scores of the pairwise tests in the result.
    pub keep_pairwise_null: bool,
    /// Accumulation mode of the score sums ([`SumMode::R80`] is bit-exact
    /// with R but slower).
    pub sum_mode: SumMode,
    /// Number of worker threads (`None` = rayon's default / global pool).
    pub threads: Option<usize>,
    /// Further simulation options (`strict_r` overrides the edge order).
    pub sim: SimOptions,
}

impl Default for TreeWasOptions {
    fn default() -> Self {
        TreeWasOptions {
            phen_type: None,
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
            strict_r: false,
            logical_input: false,
            keep_numeric_phen_values: false,
            pairwise: true,
            keep_simulated: false,
            keep_reconstruction: false,
            keep_pairwise_null: false,
            sum_mode: SumMode::Fast,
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
        for (ti, t) in self.tests.iter().enumerate() {
            if let Some(s) = &t.sig {
                for (k, &l) in s.locus.iter().enumerate() {
                    if let Some(row) = loci.iter().position(|&x| x + 1 == l) {
                        score[ti][row] = s.score[k];
                        p_value[ti][row] = s.p_value[k];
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
            counts,
        })
    }
}

fn secs(t: Instant) -> f64 {
    t.elapsed().as_secs_f64()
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
    match opts.threads {
        Some(n) if n > 0 => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .map_err(|e| Error::InvalidArgument(format!("cannot build thread pool: {e}")))?;
            pool.install(|| treewas_impl(snps, phen, tree, opts))
        }
        _ => treewas_impl(snps, phen, tree, opts),
    }
}

fn treewas_impl(
    snps_in: SnpMatrix,
    phen_in: Phenotype,
    tree_in: Tree,
    opts: &TreeWasOptions,
) -> Result<TreeWasResult> {
    let t_start = Instant::now();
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
    let mode = if opts.strict_r {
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

    // ---- phenotype reconstruction
    let t0 = Instant::now();
    let phen_rec = if need_rec {
        let r = reconstruct_phenotype(
            &prep.phen_num,
            &prep.tree,
            opts.phen_reconstruction,
            prep.rec_method,
            AsrOptions {
                polytomies: mode,
                tie: TieBreak::First,
            },
        )?;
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

    // ---- 1) null simulation plan
    let t0 = Instant::now();
    log::info!("planning the simulation of {n_sim} null loci");
    let sim_opts = SimOptions {
        strict_r_edge_order: opts.strict_r || opts.sim.strict_r_edge_order,
        ..opts.sim
    };
    let sim = NullSimulation::plan(&prep.tree, n_sim, &n_subs, opts.seed, &sim_opts)?;
    timings.plan = secs(t0);

    // ---- scoring contexts
    let ctg = prep.phen_type_var == Some(PhenType::Categorical);
    let score_opts = ScoreOptions {
        correct_prop: opts.correct_prop,
        categorical: ctg,
        sum_mode: opts.sum_mode,
        strict_r: opts.strict_r,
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
        Ok(if opts.strict_r {
            k.logical_output(logical)
        } else {
            k.fixed_ambiguity(true)
        })
    };
    let recon_real = if need_rec {
        Some(match opts.snps_reconstruction {
            AsrType::Parsimony => Recon::Acctran(acctran(real_levels, opts.logical_input)?),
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
    let snps_rec = real.rec.map(|data| RecMatrix {
        n_nodes: prep.tree.n_nodes(),
        n_cols: n_clean,
        data,
    });

    // ---- 3) simulated loci
    let t0 = Instant::now();
    let mask = SimMask::new(&prep.snps, opts.strict_r);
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
        nan_policy: if opts.strict_r {
            NanPolicy::Error
        } else {
            NanPolicy::Drop
        },
    };
    let input_levels = prep.phen_input.levels();
    // phenotype of the rows of the contingency table (categorical): tree
    // aligned (default) or input order as in R (strict, if sizes agree)
    let cat_rows: Vec<Option<usize>> =
        if opts.strict_r && prep.phen_input.len() == prep.snps.n_rows() {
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
    let names: Vec<String> = prep.snps.col_names().to_vec();
    let mut results: Vec<TestResult> = Vec::new();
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
        results.push(TestResult {
            test: t,
            corr_dat,
            corr_sim,
            p_vals: r.p_vals,
            threshold: r.threshold,
            min_p: r.min_p,
            n_nan_sim: r.n_nan_sim,
            sig: table,
        });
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
                sum_mode: opts.sum_mode,
                strict: opts.strict_r,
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
        timings,
    })
}
