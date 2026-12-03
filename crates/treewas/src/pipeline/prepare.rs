//! Input preparation of the `treeWAS()` driver: tree preparation, label
//! cross-checks, removal of individuals and loci, row alignment and the
//! phenotype typing logic (`treeWAS.R`, "HANDLE TREE" … "Handle phen").

use std::collections::HashSet;

use super::{PhenKind, PhenTransform, PhenType, RemovedIndividual, RemovedLocus, TreeWasOptions};
use crate::asr::AsrMethod;
use crate::data::{NA, Phenotype, SnpMatrix};
use crate::error::{Error, Result};
use crate::tree::Tree;

/// Everything downstream stages need, in the state R has after
/// "Handle phen".
pub(crate) struct Prepared {
    /// The tree as `dat$tree` (after `drop.tip`, negative lengths zeroed;
    /// *not* re-reordered).
    pub tree: Tree,
    /// Cleaned genotypes, rows in tree tip order.
    pub snps: SnpMatrix,
    /// Cleaned phenotype (raw values), in tree tip order.
    pub phen_aligned: Phenotype,
    /// The phenotype as given (all individuals, input order).
    pub phen_input: Phenotype,
    /// Numeric phenotype as passed to the association tests (tree tip
    /// order).
    pub phen_num: Vec<f64>,
    /// R's `phen.type` variable after the driver's own updates.
    pub phen_type_var: Option<PhenType>,
    /// Effective kind.
    pub kind: PhenKind,
    /// `phen.rec.method`.
    pub rec_method: AsrMethod,
    /// Number of loci of the input matrix (`n.snps`).
    pub n_input_loci: usize,
    /// Removed individuals.
    pub removed_individuals: Vec<RemovedIndividual>,
    /// Removed loci.
    pub removed_loci: Vec<RemovedLocus>,
    /// R warnings.
    pub warnings: Vec<String>,
    /// R `cat()` notices.
    pub notices: Vec<String>,
}

fn preview(v: &[&String]) -> String {
    let shown: Vec<&str> = v.iter().take(5).map(|s| s.as_str()).collect();
    let more = if v.len() > 5 {
        format!(" … ({} in total)", v.len())
    } else {
        String::new()
    };
    format!("{}{}", shown.join(", "), more)
}

fn check_labels(tree: &Tree, snps: &SnpMatrix, phen: &Phenotype) -> Result<()> {
    let tips: HashSet<&str> = tree.tip_label.iter().map(|s| s.as_str()).collect();
    let rows: HashSet<&str> = snps.row_names().iter().map(|s| s.as_str()).collect();
    let phens: HashSet<&str> = phen.names().iter().map(|s| s.as_str()).collect();
    let missing = |a: &[String], b: &HashSet<&str>| -> Vec<String> {
        a.iter()
            .filter(|x| !b.contains(x.as_str()))
            .cloned()
            .collect()
    };
    let check = |what: String, miss: Vec<String>| -> Result<()> {
        if miss.is_empty() {
            Ok(())
        } else {
            let refs: Vec<&String> = miss.iter().collect();
            Err(Error::InvalidData(format!("{what}: {}", preview(&refs))))
        }
    };
    check(
        "tree tip(s) absent from the SNP matrix rows".into(),
        missing(&tree.tip_label, &rows),
    )?;
    check(
        "SNP matrix row(s) absent from the tree tips".into(),
        missing(snps.row_names(), &tips),
    )?;
    check(
        "tree tip(s) absent from the phenotype".into(),
        missing(&tree.tip_label, &phens),
    )?;
    check(
        "phenotype individual(s) absent from the tree tips".into(),
        missing(phen.names(), &tips),
    )?;
    Ok(())
}

/// Port of the driver up to and including "Handle phen".
pub(crate) fn prepare(
    snps_in: SnpMatrix,
    phen_in: Phenotype,
    tree_in: &Tree,
    opts: &TreeWasOptions,
) -> Result<Prepared> {
    let mut warnings: Vec<String> = Vec::new();
    let mut notices: Vec<String> = Vec::new();
    let n_input_loci = snps_in.n_cols();
    let phen_in = apply_transform(phen_in, opts)?;

    // ---- tree: pruningwise, rooted (midpoint if not)
    let mut tree = tree_in.prepare_like_treewas()?;
    check_labels(&tree, &snps_in, &phen_in)?;
    tree.ensure_node_labels();

    let phen_input = phen_in.clone();
    let mut snps = snps_in;
    let mut phen = phen_in;
    let mut removed_individuals: Vec<RemovedIndividual> = Vec::new();
    let mut removed_loci: Vec<RemovedLocus> = Vec::new();

    // ---- individuals with missing phenotype
    let miss: Vec<String> = phen
        .missing_indices()
        .into_iter()
        .map(|i| phen.names()[i].clone())
        .collect();
    if !miss.is_empty() {
        warnings.push(format!(
            "The phenotypic variable for individual(s) {} is missing. \
             Removing these individuals from the analysis.",
            miss.join(", ")
        ));
        let keep: Vec<usize> = (0..phen.len()).filter(|&i| !phen.is_missing(i)).collect();
        phen = phen.select(&keep)?;
        let rows: Vec<usize> = (0..snps.n_rows())
            .filter(|&i| !miss.contains(&snps.row_names()[i]))
            .collect();
        snps = snps.select_rows(&rows)?;
        tree = tree.drop_tips(&miss)?;
        for m in miss {
            removed_individuals.push(RemovedIndividual {
                id: m,
                reason: "missing_phenotype".into(),
            });
        }
    }

    // ---- binary check
    {
        let (mut has0, mut has1) = (false, false);
        for &v in snps.as_slice() {
            match v {
                0 => has0 = true,
                1 => has1 = true,
                _ => {}
            }
        }
        if !(has0 && has1) {
            return Err(Error::InvalidData("snps must be a binary matrix".into()));
        }
    }

    // ---- individuals that are NA at every locus
    let all_na = snps.all_na_rows();
    if !all_na.is_empty() {
        let labels: Vec<String> = all_na
            .iter()
            .map(|&i| snps.row_names()[i].clone())
            .collect();
        notices.push(format!(
            "Removing {} missing individual(s); only NAs in row(s).",
            labels.len()
        ));
        snps = snps.drop_rows(&all_na)?;
        let keep: Vec<usize> = (0..phen.len())
            .filter(|&i| !labels.contains(&phen.names()[i]))
            .collect();
        phen = phen.select(&keep)?;
        tree = tree.drop_tips(&labels)?;
        for l in labels {
            removed_individuals.push(RemovedIndividual {
                id: l,
                reason: "all_na_genotype_row".into(),
            });
        }
    }

    // ---- loci: all NA, then (na.rm) more than floor(3/4 n) NAs
    let n = snps.n_rows();
    let na_counts: Vec<usize> = (0..snps.n_cols())
        .map(|j| snps.col(j).iter().filter(|&&v| v == NA).count())
        .collect();
    let limit = (n as f64 * 0.75).floor() as usize;
    let mut keep_cols = Vec::with_capacity(snps.n_cols());
    for (j, &c) in na_counts.iter().enumerate() {
        let name = &snps.col_names()[j];
        if c == n {
            removed_loci.push(RemovedLocus {
                id: name.clone(),
                n_na: c,
                reason: "all_na".into(),
            });
        } else if opts.na_rm && c > limit {
            removed_loci.push(RemovedLocus {
                id: name.clone(),
                n_na: c,
                reason: "gt_75pct_na".into(),
            });
        } else {
            keep_cols.push(j);
        }
    }
    if keep_cols.len() != snps.n_cols() {
        snps = snps.select_cols(&keep_cols)?;
    }
    if opts.mode.is_upstream() && snps.n_cols() == 1 {
        return Err(Error::InvalidData(
            "upstream R: Unable to rearrange snps (a snps matrix with a single locus is \
             dropped to a vector)"
                .into(),
        ));
    }
    if snps.n_cols() == 0 {
        return Err(Error::InvalidData(
            "no loci left after removing missing data".into(),
        ));
    }

    // ---- align rows / phenotype with the tip order
    snps = snps.select_rows_by_label(&tree.tip_label)?;
    let phen_aligned = phen.select_by_label(&tree.tip_label)?;

    // ---- negative branch lengths
    let neg = tree.zero_negative_lengths();
    if neg > 0 {
        notices.push(format!("Setting {neg} negative branch lengths to zero."));
    }

    // ---- phenotype typing
    let typed = type_phenotype(&phen_aligned, &phen_input, opts, &mut warnings)?;

    Ok(Prepared {
        tree,
        snps,
        phen_aligned,
        phen_input,
        phen_num: typed.values,
        phen_type_var: typed.phen_type,
        kind: typed.kind,
        rec_method: typed.method,
        n_input_loci,
        removed_individuals,
        removed_loci,
        warnings,
        notices,
    })
}

/// `phen_transform = rank`: `rank(x, ties.method = "average")` of the
/// non-missing values (infinite values are ranked like any other).
fn apply_transform(phen: Phenotype, opts: &TreeWasOptions) -> Result<Phenotype> {
    if opts.phen_transform != PhenTransform::Rank {
        return Ok(phen);
    }
    if !phen.is_numeric() {
        return Err(Error::InvalidData(
            "phen_transform = rank needs a numeric phenotype".into(),
        ));
    }
    let idx: Vec<usize> = (0..phen.len()).filter(|&i| !phen.is_missing(i)).collect();
    let vals: Vec<f64> = idx
        .iter()
        .map(|&i| phen.value(i).unwrap_or(f64::NAN))
        .collect();
    let mut order: Vec<usize> = (0..vals.len()).collect();
    order.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
    let mut rank = vec![0.0; vals.len()];
    let mut i = 0;
    while i < order.len() {
        let mut j = i;
        while j + 1 < order.len() && vals[order[j + 1]] == vals[order[i]] {
            j += 1;
        }
        let r = (i + j) as f64 / 2.0 + 1.0;
        for &o in &order[i..=j] {
            rank[o] = r;
        }
        i = j + 1;
    }
    let mut out = vec![f64::NAN; phen.len()];
    for (k, &i) in idx.iter().enumerate() {
        out[i] = rank[k];
    }
    Phenotype::from_numeric(phen.names().to_vec(), out)
}

struct Typed {
    values: Vec<f64>,
    phen_type: Option<PhenType>,
    kind: PhenKind,
    method: AsrMethod,
}

/// 1-based rank of every value among the sorted distinct values.
fn numeric_ranks(v: &[f64]) -> Vec<f64> {
    let mut u: Vec<f64> = v.to_vec();
    u.sort_by(|a, b| a.total_cmp(b));
    u.dedup();
    v.iter()
        .map(|x| (u.partition_point(|l| l < x) + 1) as f64)
        .collect()
}

/// The "Handle phen" block: conversion to the numeric vector used by the
/// association tests and the choice of reconstruction method.
///
/// Upstream R quirk (only in [`Mode::UpstreamR`](super::Mode)): for phenotypes
/// with more than two distinct values the numeric vector is *always* replaced
/// by the factor codes `as.numeric(as.factor(.))` (a misplaced line), so a
/// continuous phenotype enters the analysis as its (tie-sharing) dense ranks.
/// Reference R and Native use the values as given.
fn type_phenotype(
    phen: &Phenotype,
    phen_input: &Phenotype,
    opts: &TreeWasOptions,
    warnings: &mut Vec<String>,
) -> Result<Typed> {
    let n = phen.len();
    let levels = phen.levels();
    let n_levs = levels.len();
    if n_levs < 2 {
        return Err(Error::InvalidData(
            "the phenotype has fewer than two distinct values among the retained individuals"
                .into(),
        ));
    }
    let numeric = phen.is_numeric();
    if numeric
        && (0..n).any(|i| phen.value(i).is_some_and(f64::is_infinite))
        && !(opts.mode.is_upstream() && n_levs > 2)
    {
        return Err(Error::InvalidData(
            "the phenotype contains infinite values; remove them or use phen_transform = rank"
                .into(),
        ));
    }
    let mut phen_type = opts.phen_type;
    // codes of the non-numeric branch: index in the levels of the *input*
    // factor (unused levels keep their place)
    let input_levels = phen_input.levels();
    let factor_codes = |p: &Phenotype| -> Vec<f64> {
        (0..p.len())
            .map(|i| {
                let r = p.raw(i).unwrap_or("");
                (input_levels.iter().position(|l| l == r).unwrap_or(0) + 1) as f64
            })
            .collect()
    };
    let numeric_values = |p: &Phenotype| -> Vec<f64> {
        (0..p.len())
            .map(|i| p.value(i).unwrap_or(f64::NAN))
            .collect()
    };
    let (values, method);
    if n_levs == 2 {
        values = if numeric {
            numeric_values(phen)
        } else {
            factor_codes(phen)
        };
        let mut m = AsrMethod::Discrete;
        if phen_type == Some(PhenType::Continuous) {
            m = AsrMethod::Continuous;
            warnings.push("phen is binary. Are you sure phen.type is 'continuous'?".into());
        }
        method = m;
    } else {
        values = if numeric {
            let v = numeric_values(phen);
            if opts.mode.is_upstream() {
                // upstream R bug: the numeric phenotype is replaced by its dense ranks
                numeric_ranks(&v)
            } else {
                v
            }
        } else {
            phen_type = Some(PhenType::Categorical);
            warnings.push(
                "phen has more than 2 levels but is not numeric. \
                 Setting phen.type to 'categorical'."
                    .into(),
            );
            factor_codes(phen)
        };
        let mut m = AsrMethod::Continuous;
        let prop_u = n_levs as f64 / n as f64;
        match phen_type {
            Some(PhenType::Discrete) => {
                m = AsrMethod::Discrete;
                if prop_u > 0.5 {
                    warnings.push(format!(
                        "Performing discrete reconstruction, although phen is {}% unique. \
                         Are you sure phen.type is 'discrete' not 'continuous'?",
                        ((prop_u * 100.0).round() / 100.0 * 100.0).round()
                    ));
                }
                if n_levs < 6 {
                    warnings.push(format!(
                        "Your phen has only {n_levs} unique values. Are you sure phen.type is \
                         'discrete' not 'categorical'? (If values should be treated as levels \
                         and not as meaningful numbers, set phen.type to 'categorical')."
                    ));
                }
            }
            Some(PhenType::Categorical) => {
                m = AsrMethod::Discrete;
                if n_levs > 5 {
                    warnings.push(format!(
                        "Association tests with categorical traits work best with fewer levels: \
                         your phen has {n_levs} levels. Are you sure phen.type is 'categorical' \
                         not 'discrete'? If categorical, consider eliminating some levels by \
                         collapsing similar ones or removing levels with few individuals."
                    ));
                }
            }
            Some(PhenType::Continuous) | None => {
                if n_levs < 6 {
                    warnings.push(format!(
                        "Your phen is being treated as continuous, but it has only {n_levs} \
                         unique values. Set phen.type to 'discrete' or 'categorical' if these \
                         better describe your data."
                    ));
                }
            }
        }
        method = m;
    }
    if values.iter().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "NAs created while converting the phenotype to numeric".into(),
        ));
    }
    let kind = if n_levs == 2 {
        PhenKind::Binary
    } else {
        match phen_type {
            Some(PhenType::Categorical) => PhenKind::Categorical,
            Some(PhenType::Discrete) => PhenKind::Discrete,
            _ => PhenKind::Continuous,
        }
    };
    Ok(Typed {
        values,
        phen_type,
        kind,
        method,
    })
}
