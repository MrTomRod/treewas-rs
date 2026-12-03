//! Ancestral state reconstruction: Fitch substitution counts, ACCTRAN
//! parsimony, discrete and continuous maximum likelihood.
//!
//! Ports of treeWAS' `asr()`, `get.ancestral.pars()` (`reconstruct.R`) and
//! `get.fitch.n.mts()` (`fitch.R`) together with the phangorn/phytools
//! routines they call (`fitch`, `pace`, `pml` + `ancestral.pml`, `fastAnc`).
//!
//! | R | Rust |
//! |---|------|
//! | `get.fitch.n.mts` | [`fitch::fitch_n_subs`], [`fitch::FitchKernel`], [`fitch::n_subs_distribution`] |
//! | `get.ancestral.pars` (matrix) | [`parsimony::Acctran`], [`parsimony::acctran_snps`] |
//! | `get.ancestral.pars` (vector) | [`parsimony::acctran_phen`] |
//! | `asr(type = "ML", method = "discrete")` | [`ml::ml_snps`], [`ml::ml_phen_discrete`] |
//! | `asr(type = "ML", method = "continuous")` (vector) | [`continuous::fast_anc`] |
//! | `asr(var = phen, …)` | [`front::reconstruct_phenotype`] |
//!
//! # Conventions
//!
//! * Node order of all results is `tips (tree tip id order), internal nodes
//!   (node id order)` = `c(tree$tip.label, tree$node.label)`.
//! * Reconstructed values at a node are `f64`; **NaN means `NA`**.
//! * Tree arguments are the trees "as the driver has them"; each function
//!   applies the `reorder.phylo` calls R applies at the same place (the
//!   edge order is observable: ACCTRAN tie-breaking on multifurcations and
//!   the random-number consumption order of ML ties).
//! * NA genotypes: **third state** in parsimony/ML reconstruction
//!   (`levels = sort(unique(x), na.last = TRUE)`), but **ambiguity** (free
//!   wildcard) in the Fitch score.
//!
//! # R quirks and how they are handled
//!
//! See the documentation of [`parsimony`] (ACCTRAN fractional values,
//! multifurcations, the `tmp[tmp[,2] > Ntip, ]` degenerate case), [`fitch`]
//! (random `multi2di`) and [`ml`] (random `max.col` ties).

pub mod continuous;
pub mod fitch;
pub mod front;
pub mod ml;
pub mod parsimony;
pub(crate) mod program;

pub use continuous::fast_anc;
pub use fitch::{FitchKernel, Polytomies, fitch_n_subs, n_subs_distribution};
pub use front::{AsrMethod, AsrOptions, AsrType, PhenReconstruction, reconstruct_phenotype};
pub(crate) use front::{ML_MAX_STATES, reconstruct_phenotype_keep_parsimony_if_ml_impossible};
pub use ml::{TieBreak, ml_phen_discrete, ml_posteriors, ml_snps, ml_snps_with_ties, ml_tips};
pub use parsimony::{Acctran, PolytomyMode, acctran_phen, acctran_snps, acctran_snps_opts};

use crate::data::{NA, SnpMatrix};
use crate::error::{Error, Result};
use crate::tree::Tree;

/// Genotype states present in a matrix, in `sort(unique(x), na.last = TRUE)`
/// order (`0`, `1`, `NA`).
///
/// The state set is a property of the **whole matrix** (R computes
/// `snps.levels` once per call): a matrix containing a single `NA` makes
/// every column a three-state character, which matters for ML (the model has
/// three states for all columns) and for the "binary branch" of
/// `get.ancestral.pars`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SnpLevels {
    /// Value `0` occurs.
    pub has0: bool,
    /// Value `1` occurs.
    pub has1: bool,
    /// `NA` occurs (and is then a state).
    pub has_na: bool,
}

impl SnpLevels {
    /// Levels of a matrix.
    pub fn from_matrix(m: &SnpMatrix) -> SnpLevels {
        Self::from_values(m.as_slice())
    }

    /// Levels of a flat slice of genotype codes (`0`, `1`, [`NA`]).
    pub fn from_values(v: &[u8]) -> SnpLevels {
        let mut l = SnpLevels {
            has0: false,
            has1: false,
            has_na: false,
        };
        for &x in v {
            match x {
                0 => l.has0 = true,
                1 => l.has1 = true,
                _ => l.has_na = true,
            }
        }
        l
    }

    /// Number of states (`length(snps.levels)`).
    pub fn n_states(&self) -> usize {
        self.has0 as usize + self.has1 as usize + self.has_na as usize
    }

    /// Number of non-NA states.
    pub fn n_real(&self) -> usize {
        self.has0 as usize + self.has1 as usize
    }

    /// State index (0-based, in level order) of genotype code `x`
    /// (`x` must be a present level).
    pub fn index_of(&self, x: u8) -> usize {
        match x {
            0 => 0,
            1 => self.has0 as usize,
            _ => self.has0 as usize + self.has1 as usize,
        }
    }

    /// Value of the level with 0-based index `i` (`NaN` for the NA level).
    pub fn value_of(&self, i: usize) -> f64 {
        let mut idx = 0;
        if self.has0 {
            if i == idx {
                return 0.0;
            }
            idx += 1;
        }
        if self.has1 {
            if i == idx {
                return 1.0;
            }
            idx += 1;
        }
        let _ = idx;
        f64::NAN
    }
}

/// Reconstructed values at all nodes of a tree for many loci: column-major
/// `n_nodes × n_cols`, rows = tips then internal nodes.  `NaN` = `NA`.
#[derive(Clone, Debug, PartialEq)]
pub struct RecMatrix {
    /// Rows (nodes).
    pub n_nodes: usize,
    /// Columns (loci).
    pub n_cols: usize,
    /// Column-major values.
    pub data: Vec<f64>,
}

impl RecMatrix {
    /// Column `j`.
    pub fn col(&self, j: usize) -> &[f64] {
        &self.data[j * self.n_nodes..(j + 1) * self.n_nodes]
    }

    /// Value at (`node`, locus `j`).
    pub fn get(&self, node: usize, j: usize) -> f64 {
        self.data[j * self.n_nodes + node]
    }

    /// `true` if every value is `0`, `1` or `NaN`.
    pub fn is_hard(&self) -> bool {
        self.data
            .iter()
            .all(|&v| v.is_nan() || v == 0.0 || v == 1.0)
    }

    /// Convert to [`SnpMatrix`] codes (`NaN` → [`NA`]); `None` if any value
    /// is fractional.
    pub fn to_u8(&self) -> Option<Vec<u8>> {
        self.data
            .iter()
            .map(|&v| {
                if v.is_nan() {
                    Some(NA)
                } else if v == 0.0 {
                    Some(0)
                } else if v == 1.0 {
                    Some(1)
                } else {
                    None
                }
            })
            .collect()
    }
}

/// For every tip of `tree` (in tip id order) the row of `row_names` carrying
/// its label (R: `ord <- match(tree$tip.label, rownames(snps))`).
pub fn tip_row_order(tree: &Tree, row_names: &[String]) -> Result<Vec<usize>> {
    use std::collections::HashMap;
    let mut map: HashMap<&str, usize> = HashMap::with_capacity(row_names.len());
    for (i, r) in row_names.iter().enumerate() {
        map.entry(r.as_str()).or_insert(i);
    }
    tree.tip_label
        .iter()
        .map(|l| {
            map.get(l.as_str())
                .copied()
                .ok_or_else(|| Error::InvalidData(format!("tree tip '{l}' has no row in the data")))
        })
        .collect()
}

/// Reorder the rows of a column-major `n_rows × n_cols` genotype block so
/// that row `i` of the result is row `order[i]` of the input.
pub(crate) fn permute_rows(data: &[u8], n_rows: usize, order: &[usize]) -> Vec<u8> {
    let n_cols = data.len().checked_div(n_rows).unwrap_or(0);
    let nt = order.len();
    let mut out = vec![0u8; nt * n_cols];
    for j in 0..n_cols {
        let src = &data[j * n_rows..(j + 1) * n_rows];
        let dst = &mut out[j * nt..(j + 1) * nt];
        for (d, &o) in dst.iter_mut().zip(order) {
            *d = src[o];
        }
    }
    out
}
