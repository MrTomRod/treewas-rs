//! Front door for phenotype reconstruction: the vector branch of treeWAS'
//! `asr(var, tree, type, method)` (`reconstruct.R`), i.e. the decision logic
//! that chooses between parsimony, discrete ML and continuous ML.

use super::continuous::fast_anc;
use super::ml::{TieBreak, ml_phen_discrete};
use super::parsimony::{PolytomyMode, acctran_phen, r_acctran_fails};
use crate::error::{Error, Result};
use crate::tree::Tree;

/// `type` argument of `asr()`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AsrType {
    /// `"parsimony"` (ACCTRAN).
    Parsimony,
    /// `"ML"` (`"ace"` is a deprecated alias).
    Ml,
}

/// `method` argument of `asr()` (only used for `type = "ML"`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AsrMethod {
    /// `"discrete"`: `phangorn::pml` + `ancestral.pml`.
    Discrete,
    /// `"continuous"`: `phytools::fastAnc`.
    Continuous,
}

/// Behavioural switches that are not part of R's `asr()` signature.
#[derive(Default)]
pub struct AsrOptions<'a> {
    /// Multifurcation handling of parsimony reconstruction.
    pub polytomies: PolytomyMode,
    /// Tie breaking of discrete ML.
    pub tie: TieBreak<'a>,
}

/// Result of [`reconstruct_phenotype`].
#[derive(Clone, Debug, PartialEq)]
pub struct PhenReconstruction {
    /// Value at every node, tips first (tree tip id order, then internal
    /// nodes in id order).  **`NaN` = `NA`** (ambiguous parsimony node with
    /// more than two levels).  Binary parsimony may give `0.5` for an
    /// ambiguous node.
    pub values: Vec<f64>,
    /// Reconstruction type actually used after `asr()`'s coercions.
    pub used_type: AsrType,
    /// Method actually used (meaningful for [`AsrType::Ml`]).
    pub used_method: AsrMethod,
    /// Number of distinct phenotype levels.
    pub n_levels: usize,
    /// `true` if the phenotype is constant (all nodes get the single level).
    pub constant: bool,
    /// `true` if R's ACCTRAN would have thrown on this tree and fallen back
    /// to MPR (not ported; ACCTRAN was used here, see [`r_acctran_fails`]).
    pub r_would_use_mpr: bool,
}

fn positive_lengths(tree: &Tree) -> Tree {
    let mut t = tree.clone();
    if t.edge_length.iter().any(|&x| x <= 0.0) {
        for x in t.edge_length.iter_mut() {
            if *x <= 0.0 {
                *x = 1e-10;
            }
        }
    }
    t
}

/// Phenotype branch of `asr(var, tree, type, method)`.
///
/// `values` are the phenotype values **in tree tip id order** (R re-aligns
/// by names), `NaN` is not allowed ("no NAs allowed in phen variables").
///
/// Decision logic, as in R, with `n_levels` distinct values:
///
/// * one level → constant reconstruction;
/// * two levels → `type`/`method` as requested;
/// * more levels: `method = continuous` forces `type = ML`;
///   `n_levels / length(values) > 0.75` forces `type = ML` when
///   parsimony was requested.
///
/// Then parsimony → [`acctran_phen`]; ML discrete → [`ml_phen_discrete`]
/// (edge lengths `<= 0` are replaced by `1e-10`); ML continuous → tip values
/// followed by [`fast_anc`] on the tree with the same replacement.
///
/// Invalid `type`/`method` strings (R's other coercions) cannot occur with
/// the enums.
pub fn reconstruct_phenotype(
    values: &[f64],
    tree: &Tree,
    ty: AsrType,
    method: AsrMethod,
    opts: AsrOptions<'_>,
) -> Result<PhenReconstruction> {
    reconstruct_phenotype_impl(values, tree, ty, method, opts, false)
}

/// Largest number of states of discrete ML reconstruction.
pub(crate) const ML_MAX_STATES: usize = 200;

/// [`reconstruct_phenotype`] for callers that prefer a result over R's
/// coercion when R's `> 75 % unique values → ML` switch would hit the state
/// limit of discrete ML ([`ML_MAX_STATES`]): parsimony is kept instead.
/// Everything else is identical to [`reconstruct_phenotype`].
pub(crate) fn reconstruct_phenotype_keep_parsimony_if_ml_impossible(
    values: &[f64],
    tree: &Tree,
    ty: AsrType,
    method: AsrMethod,
    opts: AsrOptions<'_>,
) -> Result<PhenReconstruction> {
    reconstruct_phenotype_impl(values, tree, ty, method, opts, true)
}

fn reconstruct_phenotype_impl(
    values: &[f64],
    tree: &Tree,
    ty: AsrType,
    method: AsrMethod,
    opts: AsrOptions<'_>,
    keep_parsimony: bool,
) -> Result<PhenReconstruction> {
    if values.len() != tree.n_tips {
        return Err(Error::InvalidArgument(format!(
            "phenotype has {} values but the tree has {} tips",
            values.len(),
            tree.n_tips
        )));
    }
    if values.iter().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "no NAs allowed in phen variables for reconstruction".into(),
        ));
    }
    let mut levs = values.to_vec();
    levs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    levs.dedup();
    let n_levels = levs.len();
    if n_levels == 0 {
        return Err(Error::InvalidData("empty phenotype".into()));
    }
    let mut used_type = ty;
    let used_method = method;
    if n_levels != 2 {
        if method == AsrMethod::Continuous && used_type != AsrType::Ml {
            used_type = AsrType::Ml;
        }
        let too_many_for_ml =
            keep_parsimony && method == AsrMethod::Discrete && n_levels > ML_MAX_STATES;
        if n_levels as f64 / values.len() as f64 > 0.75
            && used_type == AsrType::Parsimony
            && !too_many_for_ml
        {
            used_type = AsrType::Ml;
        }
    }
    let nn = tree.n_nodes();
    if n_levels == 1 {
        return Ok(PhenReconstruction {
            values: vec![levs[0]; nn],
            used_type,
            used_method,
            n_levels,
            constant: true,
            r_would_use_mpr: false,
        });
    }
    let mut r_would_use_mpr = false;
    let out = match used_type {
        AsrType::Parsimony => {
            r_would_use_mpr = r_acctran_fails(tree);
            acctran_phen(values, tree, opts.polytomies)?
        }
        AsrType::Ml => match used_method {
            AsrMethod::Discrete => ml_phen_discrete(values, tree, opts.tie)?,
            AsrMethod::Continuous => {
                let t = positive_lengths(tree);
                let mut v = values.to_vec();
                v.extend(fast_anc(&t, values)?);
                v
            }
        },
    };
    Ok(PhenReconstruction {
        values: out,
        used_type,
        used_method,
        n_levels,
        constant: false,
        r_would_use_mpr,
    })
}
