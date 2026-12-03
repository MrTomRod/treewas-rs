//! Post-hoc pairwise tests of the categorical branch of `treeWAS()`
//! (`treeWAS.R`, "PAIRWISE categorical assoc tests").
//!
//! For every pair of phenotype levels the three tests are re-run on the
//! significant loci (real data) and on **all** simulated loci (null) with
//! `correct.prop = TRUE`, `categorical = FALSE`; the phenotype is recoded to
//! 0/1 for the pair and every other individual/node becomes `NA`.
//!
//! # Behaviour (reference R and Native)
//!
//! * The terminal test uses the individuals of the pair; the simultaneous and
//!   subsequent tests use all nodes (with `NA` outside the pair); the
//!   contingency table counts the individuals of the pair.
//! * `NA` scores are replaced by 0 before thresholds are computed.
//! * The pairs are the combinations of the phenotype levels in order of first
//!   appearance at the tips (`combn(unique(phen.rec))` in R: every level occurs
//!   at the tips, which come first), so no reconstruction is needed for a
//!   terminal-only run.
//! * The analysed loci are the significant loci, found by name.
//!
//! # Upstream R bugs (only [`Mode::UpstreamR`](super::Mode))
//!
//! * R coerces the significant *locus names* with `as.numeric` and uses them
//!   as column indices: with non-numeric names the whole step is silently
//!   skipped, with numeric names that differ from the column position it
//!   analyses other loci.
//! * R subsets the genotype rows (tree order) with positions computed from the
//!   phenotype in *input* order (replayed positionally when no individual was
//!   removed, else the aligned order is used with a warning).
//! * Once the simultaneous test has been processed all rows stay selected for
//!   the following tests and the contingency table (a leaked `r.toKeep`).
//! * R fails when only the terminal test is requested (the pairs come from the
//!   phenotype reconstruction); not replayed.

use super::engine::{Job, JobInput, Recon, SimMask, TipSource, run};
use super::prepare::Prepared;
use crate::data::SnpMatrix;
use crate::error::{Error, Result};
use crate::scores::{Edges, ScoreContext, ScoreOptions, Test};
use crate::significance::{CategoricalCounts, SigOptions, categorical_counts, get_sig_snps};
use crate::simulate::NullSimulation;
use crate::tree::Tree;

/// Result of one test for one pair of phenotype levels.
#[derive(Clone, Debug)]
pub struct PairTestResult {
    /// The test.
    pub test: Test,
    /// Scores of the analysed (significant) loci, `NA` → 0.
    pub corr_dat: Vec<f64>,
    /// Null scores (only if [`TreeWasOptions::keep_pairwise_null`](super::TreeWasOptions) is set).
    pub corr_sim: Option<Vec<f64>>,
    /// p-values of the analysed loci.
    pub p_vals: Vec<f64>,
    /// Adjusted q-values of the analysed loci (`Some` for [`Correction::Bh`](super::Correction::Bh)
    /// and [`Correction::By`](super::Correction::By)).
    pub q_vals: Option<Vec<f64>>,
    /// Significance threshold.
    pub threshold: f64,
    /// Smallest resolvable p-value.
    pub min_p: f64,
    /// Indices (into [`PairResult::loci`]) of the loci significant for this
    /// pair, by decreasing `|score|`.
    pub sig_indices: Vec<usize>,
    /// Their names.
    pub sig_names: Vec<String>,
}

/// Pairwise results for one pair of phenotype levels (`pairwise.combined`
/// row block + `pairwise.tests`).
#[derive(Clone, Debug)]
pub struct PairResult {
    /// Pair name such as `beta_alpha`.
    pub name: String,
    /// The two phenotype levels (labels).
    pub levels: [String; 2],
    /// 1-based positions of the analysed loci (`SNP.locus`).
    pub loci: Vec<usize>,
    /// Their names.
    pub locus_names: Vec<String>,
    /// Number of tests (of those run) in which each locus is significant
    /// for this pair (`pw.sig`).
    pub pw_sig: Vec<u32>,
    /// Per-test results.
    pub tests: Vec<PairTestResult>,
    /// Contingency counts (`G0P<level>`, `G1P<level>`).
    pub counts: CategoricalCounts,
}

/// All pairwise results.
#[derive(Clone, Debug)]
pub struct PairwiseResult {
    /// One entry per pair in R's `combn` order.
    pub pairs: Vec<PairResult>,
}

pub(crate) struct PairwiseInput<'a> {
    pub prep: &'a Prepared,
    pub tree: &'a Tree,
    pub edges: &'a Edges,
    pub phen_rec: Option<&'a [f64]>,
    pub tests: &'a [Test],
    pub combined: &'a [String],
    pub snps: &'a SnpMatrix,
    pub sim: &'a NullSimulation,
    pub mask: &'a SimMask,
    pub recon_real: Option<&'a Recon>,
    pub recon_sim: Option<&'a Recon>,
    pub sig: SigOptions,
    pub sum_mode: crate::rstats::SumMode,
    pub strict: bool,
    pub keep_null: bool,
}

fn label_of(prep: &Prepared, value: f64) -> Option<String> {
    if value.is_nan() {
        return None;
    }
    (0..prep.phen_num.len())
        .find(|&i| prep.phen_num[i] == value)
        .and_then(|i| prep.phen_aligned.raw(i).map(str::to_string))
}

/// 0/1 coding of the labels in `lab` for the pair (`as.numeric(as.factor())-1`
/// over the present values; sorted levels).
fn code_pair(lab: &[Option<String>], pair: &[String; 2]) -> Vec<f64> {
    let mut present: Vec<&String> = pair
        .iter()
        .filter(|p| lab.iter().any(|l| l.as_ref() == Some(*p)))
        .collect();
    present.sort();
    lab.iter()
        .map(|l| match l {
            Some(s) => present
                .iter()
                .position(|p| *p == s)
                .map_or(f64::NAN, |k| k as f64),
            None => f64::NAN,
        })
        .collect()
}

pub(crate) fn run_pairwise(
    inp: &PairwiseInput<'_>,
    warnings: &mut Vec<String>,
) -> Result<Option<PairwiseResult>> {
    let prep = inp.prep;
    let n_cols = inp.snps.n_cols();
    // ---- significant loci
    let mut sig: Vec<usize> = Vec::new();
    if inp.strict {
        for name in inp.combined {
            match name.trim().parse::<f64>() {
                Ok(v) if v.is_finite() => {
                    if v < 1.0 || v as usize > n_cols || v.fract() != 0.0 {
                        return Err(Error::InvalidData(format!(
                            "strict R: locus name '{name}' is not a valid column index"
                        )));
                    }
                    sig.push(v as usize - 1);
                }
                _ => {
                    warnings.push(
                        "NAs introduced by coercion: pairwise tests skipped because the \
                         significant locus names are not numeric (as in R)"
                            .into(),
                    );
                    return Ok(None);
                }
            }
        }
    } else {
        for name in inp.combined {
            let j = inp
                .snps
                .col_names()
                .iter()
                .position(|c| c == name)
                .ok_or_else(|| Error::InvalidData(format!("unknown significant locus '{name}'")))?;
            sig.push(j);
        }
    }
    sig.sort_unstable();
    sig.dedup();
    if sig.is_empty() {
        return Ok(None);
    }
    if inp.strict && sig.len() == 1 {
        return Err(Error::InvalidData(
            "upstream R: 'x' must be an array of at least two dimensions (the pairwise step \
             fails with exactly one significant locus)"
                .into(),
        ));
    }
    let n = inp.tree.n_tips;
    let nn = inp.tree.n_nodes();
    // ---- labels
    let ph_lab: Vec<Option<String>> = if inp.strict && prep.phen_input.len() == n {
        (0..n)
            .map(|i| prep.phen_input.raw(i).map(str::to_string))
            .collect()
    } else {
        if inp.strict {
            warnings.push(
                "strict R: individuals were removed, so the input-order phenotype of the \
                 pairwise step cannot be reproduced; using the tree-aligned phenotype"
                    .into(),
            );
        }
        (0..n)
            .map(|i| prep.phen_aligned.raw(i).map(str::to_string))
            .collect()
    };
    // node labels (only the simultaneous / subsequent tests need them)
    let pr_lab: Vec<Option<String>> = match inp.phen_rec {
        Some(rec) => rec.iter().map(|&v| label_of(prep, v)).collect(),
        None => Vec::new(),
    };
    // the pairs: levels in order of first appearance at the tips (= `unique(phen.rec)`, since every
    // level occurs at the tips, which come first; no reconstruction needed)
    let mut uniq: Vec<String> = Vec::new();
    for i in 0..n {
        if let Some(l) = prep.phen_aligned.raw(i)
            && !uniq.iter().any(|u| u == l)
        {
            uniq.push(l.to_string());
        }
    }
    if uniq.len() < 2 {
        return Ok(None);
    }
    let mut pairs: Vec<[String; 2]> = Vec::new();
    for a in 0..uniq.len() {
        for b in a + 1..uniq.len() {
            pairs.push([uniq[a].clone(), uniq[b].clone()]);
        }
    }
    // ---- jobs for all pairs and tests
    let base = ScoreOptions {
        correct_prop: true,
        categorical: false,
        sum_mode: inp.sum_mode,
        strict_r: inp.strict,
    };
    let mut jobs: Vec<Job> = Vec::new();
    let mut final_rows: Vec<Vec<usize>> = Vec::new();
    for pair in &pairs {
        let ph_mask: Vec<Option<String>> = ph_lab
            .iter()
            .map(|l| l.clone().filter(|s| pair.contains(s)))
            .collect();
        let pr_mask: Vec<Option<String>> = pr_lab
            .iter()
            .map(|l| l.clone().filter(|s| pair.contains(s)))
            .collect();
        let ph = code_pair(&ph_mask, pair);
        let pr = code_pair(&pr_mask, pair);
        if pr.is_empty() && inp.tests.iter().any(|t| t.uses_reconstruction()) {
            return Err(Error::InvalidArgument(
                "pairwise tests need the phenotype reconstruction".into(),
            ));
        }
        let keep: Vec<usize> = (0..n).filter(|&i| !ph[i].is_nan()).collect();
        let mut full = false;
        for &t in inp.tests {
            // upstream R: once the simultaneous test has been processed, all rows stay selected
            // for the following tests and for the contingency table (leaked r.toKeep)
            if t == Test::Simultaneous && inp.strict {
                full = true;
            }
            match t {
                Test::Terminal => {
                    let (phen, rows) = if full {
                        (ph.clone(), None)
                    } else {
                        (keep.iter().map(|&i| ph[i]).collect(), Some(keep.clone()))
                    };
                    jobs.push(Job {
                        ctx: ScoreContext::new(Test::Terminal, &phen, None, base)?,
                        input: JobInput::Tips { rows },
                    });
                }
                _ => jobs.push(Job {
                    ctx: ScoreContext::new(t, &pr, Some(inp.edges), base)?,
                    input: JobInput::Nodes,
                }),
            }
        }
        final_rows.push(if full { (0..n).collect() } else { keep });
    }
    let _ = nn;
    let nt = inp.tests.len();
    // ---- scores: real (significant loci) and null (all simulated loci)
    let sub = inp.snps.select_cols(&sig)?;
    let real = run(
        inp.tree,
        &TipSource::Real(&sub),
        sub.n_cols(),
        &jobs,
        inp.recon_real,
        false,
        false,
        "pairwise real",
    )?;
    let nulls = run(
        inp.tree,
        &TipSource::Sim {
            sim: inp.sim,
            mask: inp.mask,
        },
        inp.sim.n_snps(),
        &jobs,
        inp.recon_sim,
        false,
        false,
        "pairwise null",
    )?;
    // ---- per pair results
    let names: Vec<String> = sig
        .iter()
        .map(|&j| inp.snps.col_names()[j].clone())
        .collect();
    let mut out = Vec::new();
    let mut real_scores = real.scores.into_iter();
    let mut null_scores = nulls.scores.into_iter();
    for (pi, pair) in pairs.iter().enumerate() {
        let mut tests = Vec::new();
        for &t in inp.tests {
            let mut cd = real_scores.next().unwrap_or_default();
            let mut cs = null_scores.next().unwrap_or_default();
            for v in cd.iter_mut().chain(cs.iter_mut()) {
                if v.is_nan() {
                    *v = 0.0;
                }
            }
            let r = get_sig_snps(&cd, &cs, &names, &inp.sig)?;
            tests.push(PairTestResult {
                test: t,
                corr_dat: cd,
                corr_sim: inp.keep_null.then_some(cs),
                p_vals: r.p_vals,
                q_vals: r.q_vals,
                threshold: r.threshold,
                min_p: r.min_p,
                sig_indices: r.sig_indices,
                sig_names: r.sig_names,
            });
        }
        debug_assert_eq!(tests.len(), nt);
        let mut pw_sig = vec![0u32; sig.len()];
        for t in &tests {
            for &i in &t.sig_indices {
                pw_sig[i] += 1;
            }
        }
        // contingency table over the rows kept at the end of the test loop
        let rows = &final_rows[pi];
        let m = sub.select_rows(rows)?;
        let mut present: Vec<String> = rows
            .iter()
            .filter_map(|&i| ph_lab[i].clone())
            .collect::<Vec<_>>();
        present.sort();
        present.dedup();
        let level_of: Vec<Option<usize>> = rows
            .iter()
            .map(|&i| {
                ph_lab[i]
                    .as_ref()
                    .and_then(|s| present.iter().position(|p| p == s))
            })
            .collect();
        let loci: Vec<usize> = (0..sub.n_cols()).collect();
        let counts = categorical_counts(&m, &level_of, &present, &loci)?;
        out.push(PairResult {
            name: format!("{}_{}", pair[0], pair[1]),
            levels: pair.clone(),
            loci: sig.iter().map(|&j| j + 1).collect(),
            locus_names: names.clone(),
            pw_sig,
            tests,
            counts,
        });
    }
    Ok(Some(PairwiseResult { pairs: out }))
}
