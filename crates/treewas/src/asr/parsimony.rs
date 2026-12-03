//! ACCTRAN parsimony reconstruction: port of treeWAS' `get.ancestral.pars`
//! (`phangorn::pace(tree, phyDat, type = "ACCTRAN")`).
//!
//! # What phangorn does
//!
//! `pace` → `ptree(tree, data, acctran = TRUE)`: `reorder(tree, "postorder")`,
//! a Fitch down pass over bit-set vectors (`Fitch::traverse`), then the
//! ACCTRAN pass (`Fitch::acctran_traverse`, top-down: a child's state set
//! becomes `child ∩ parent` when that is non-empty).  The returned per-node
//! matrices are the *normalised state sets*: row `r` is `1/|S|` for every
//! state in the set `S` — **fractional** whenever a set is ambiguous.
//! Tips keep their observed (one-hot) rows.
//!
//! treeWAS' post-processing of the pace output (binary branch): for a node
//! whose NA column equals exactly `1` (the set is `{NA}`) the value becomes
//! `NA`; otherwise the value is column 2 = `P(state "1") = [1 ∈ S] / |S|`.
//! The reconstructed value is therefore in `{0, 1/3, 1/2, 1, NA}`; with
//! `NA` as a third state ties among `{0,1}`, `{1,NA}` give `0.5` and
//! `{0,1,NA}` gives `1/3`.  Matrices whose non-NA levels are not exactly
//! two use the "non-binary branch": a node gets the level value if its set
//! is a singleton and `NA` otherwise.  The phenotype branch does the same:
//! binary → `P(second level)` (fractional possible), more levels →
//! singleton set → value, else `NA`.
//!
//! # R quirks
//!
//! * **Multifurcations (bug in R).** `pace` does not resolve polytomies and
//!   the C++ down pass pairs edge rows `(k, k+1)` regardless of their
//!   parent, so on a non-binary tree nodes receive sets computed from the
//!   wrong children (a non-parsimonious reconstruction; empty sets were never observed in random tests).
//!   [`PolytomyMode::Exact`] (default) fixes this with the exact n-ary
//!   Fitch–Hartigan rule (identical to R on binary trees, including ape's
//!   trifurcating root convention); [`PolytomyMode::StrictR`] replays R's
//!   garbage exactly.
//! * **Degenerate ACCTRAN error.** `ptree` indexes
//!   `tmp[tmp[, 2] > Ntip(tree), ]` without `drop = FALSE`; when exactly one
//!   edge leads to an internal node (two internal nodes in total) the
//!   result loses its dimensions and `acctran_traverse` throws.  treeWAS'
//!   phenotype wrapper then falls back to `type = "MPR"`; the SNP wrapper
//!   has no `try` and fails.  This port computes ACCTRAN normally in that
//!   case for both (MPR is not ported); see [`r_acctran_fails`].

use rayon::prelude::*;

use super::program::{Op, Program, is_binary_ape, pruningwise_then_postorder};
use super::{RecMatrix, SnpLevels, permute_rows};
use crate::data::SnpMatrix;
use crate::error::{Error, Result};
use crate::tree::Tree;

/// Treatment of multifurcating trees (see the module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PolytomyMode {
    /// Exact n-ary Fitch–Hartigan sets (fixes R's mis-pairing of edges).
    #[default]
    Exact,
    /// Replay phangorn's edge-pair traversal literally (garbage on
    /// non-binary trees, identical to `Exact` on binary trees).
    StrictR,
}

fn program_for(tree: &Tree, mode: PolytomyMode) -> Result<Program> {
    let t = pruningwise_then_postorder(tree)?;
    Ok(match mode {
        PolytomyMode::Exact => Program::exact(&t),
        PolytomyMode::StrictR => Program::literal(&t),
    })
}

/// `true` if R's `phangorn::pace(type = "ACCTRAN")` throws on `tree`
/// (exactly one edge leads to an internal node, so `ptree`'s
/// `tmp[tmp[, 2] > Ntip, ]` drops to a vector).  R's phenotype code falls
/// back to MPR there; this port does not.
pub fn r_acctran_fails(tree: &Tree) -> bool {
    tree.edge
        .iter()
        .filter(|e| e[1] as usize >= tree.n_tips)
        .count()
        == 1
}

/// Compact code of a reconstructed value (see
/// [`Acctran::reconstruct_column_codes`]): hard `0`/`1`.
pub const CODE_0: u8 = 0;
/// Hard `1`.
pub const CODE_1: u8 = 1;
/// `NA`.
pub const CODE_NA: u8 = 2;
/// Fractional `0.5`.
pub const CODE_HALF: u8 = 3;
/// Fractional `1/3`.
pub const CODE_THIRD: u8 = 4;

/// Convert a code of [`Acctran::reconstruct_column_codes`] to its value.
pub fn code_to_f64(c: u8) -> f64 {
    match c {
        CODE_0 => 0.0,
        CODE_1 => 1.0,
        CODE_HALF => 0.5,
        CODE_THIRD => 1.0 / 3.0,
        _ => f64::NAN,
    }
}

/// Allocation-free ACCTRAN reconstruction of single loci on a fixed tree
/// (`get.ancestral.pars`, matrix branch, per column).
///
/// The [`SnpLevels`] fix the state space (R derives them from the whole
/// matrix passed to one call).
#[derive(Clone, Debug)]
pub struct Acctran {
    prog: Program,
    tip_set: [u8; 3],
    /// value of a node by its final state-set mask
    value: [f64; 8],
    code: [u8; 8],
    binary_branch: bool,
    levels: SnpLevels,
}

/// Scratch space of an [`Acctran`] kernel (one per thread).
#[derive(Clone, Debug)]
pub struct AcctranWorkspace {
    sets: Vec<u8>,
}

impl Acctran {
    /// Compile the reconstruction for `tree` (`reorder(pruningwise)` then
    /// `reorder(postorder)`, as `get.ancestral.pars` → `ptree` do).
    pub fn new(tree: &Tree, levels: SnpLevels, mode: PolytomyMode) -> Result<Acctran> {
        let prog = program_for(tree, mode)?;
        let mut tip_set = [0u8; 3];
        for (code, ts) in tip_set.iter_mut().enumerate() {
            let present = match code {
                0 => levels.has0,
                1 => levels.has1,
                _ => levels.has_na,
            };
            if present {
                *ts = 1 << levels.index_of(code as u8);
            }
        }
        let (value, code) = Self::tables(levels, false);
        Ok(Acctran {
            prog,
            tip_set,
            value,
            code,
            binary_branch: levels.n_real() == 2,
            levels,
        })
    }

    /// Value/code of a node by its final state-set mask.  `fixed`: the
    /// consistent ambiguity rule (see [`Acctran::fixed_ambiguity`]); otherwise
    /// upstream's raw "state 1" column.
    fn tables(levels: SnpLevels, fixed: bool) -> ([f64; 8], [u8; 8]) {
        let mut value = [f64::NAN; 8];
        let mut code = [CODE_NA; 8];
        let na_bit = if levels.has_na {
            1u8 << levels.index_of(crate::data::NA)
        } else {
            0
        };
        for set in 1u8..8 {
            let pc = set.count_ones() as f64;
            let v = if levels.n_real() == 2 {
                // binary branch: NA iff the set is exactly {NA}
                if na_bit != 0 && set == na_bit {
                    f64::NAN
                } else if fixed {
                    // weight of state 1 among the non-missing states
                    let p0 = (levels.has0 && set & 1 != 0) as u8 as f64;
                    let p1 = (set & (1 << levels.index_of(1)) != 0) as u8 as f64;
                    p1 / (p0 + p1)
                } else if set & (1 << 1) != 0 {
                    1.0 / pc
                } else {
                    0.0
                }
            } else if set.count_ones() == 1 {
                // non-binary branch: singleton -> level value
                levels.value_of(set.trailing_zeros() as usize)
            } else {
                f64::NAN
            };
            value[set as usize] = v;
            code[set as usize] = if v.is_nan() {
                CODE_NA
            } else if v == 0.0 {
                CODE_0
            } else if v == 1.0 {
                CODE_1
            } else if v == 0.5 {
                CODE_HALF
            } else {
                CODE_THIRD
            };
        }
        (value, code)
    }

    /// Use the *consistent* treatment of ambiguous nodes (the fix of
    /// `validation/patches/0001-consistent-ambiguous-asr.patch`): the value of a
    /// binary node is the weight of state 1 among its non-missing states,
    /// `p1 / (p0 + p1)`, so `{0}→0, {1}→1, {0,1}→1/2, {1,NA}→1, {0,NA}→0,
    /// {0,1,NA}→1/2` (and `NA` for `{NA}`).  Upstream R takes the raw "state 1"
    /// column of the normalised set, which is asymmetric in the presence of the
    /// third state NA (`{1,NA}→1/2`, `{0,NA}→0`, `{0,1,NA}→1/3`).  The
    /// default (`Acctran::new`) is upstream's rule; without NA in the data both
    /// rules coincide.  No effect on the non-binary branch.
    pub fn fixed_ambiguity(mut self, fixed: bool) -> Acctran {
        let (value, code) = Self::tables(self.levels, fixed);
        self.value = value;
        self.code = code;
        self
    }

    /// Mimic `is.logical(snps)` in `get.ancestral.pars`: for logical input
    /// the binary-branch result is converted with `as.logical`, so every
    /// fractional value (`0.5`, `1/3`; ambiguous nodes) becomes `TRUE = 1`.
    /// treeWAS' simulated matrices (`snp.sim`) are logical in R.  No effect
    /// on the non-binary branch (which has no fractional values).
    ///
    /// The fixed R no longer coerces fractional values: see
    /// [`Acctran::fixed_ambiguity`] (combine with `logical_output(false)`).
    pub fn logical_output(mut self, logical: bool) -> Acctran {
        if logical && self.binary_branch {
            for i in 0..8 {
                let v = self.value[i];
                if v.is_finite() && v != 0.0 && v != 1.0 {
                    self.value[i] = 1.0;
                    self.code[i] = CODE_1;
                }
            }
        }
        self
    }

    /// Number of tips expected in `tips`.
    pub fn n_tips(&self) -> usize {
        self.prog.n_tips
    }

    /// Number of nodes reconstructed (tips + internal nodes).
    pub fn n_nodes(&self) -> usize {
        self.prog.n_nodes
    }

    /// A fresh workspace.
    pub fn workspace(&self) -> AcctranWorkspace {
        AcctranWorkspace {
            sets: vec![0; self.prog.n_slots],
        }
    }

    #[inline]
    fn compute_sets(&self, tips: &[u8], ws: &mut AcctranWorkspace) {
        debug_assert_eq!(tips.len(), self.prog.n_tips);
        for (s, &g) in ws.sets.iter_mut().zip(tips) {
            *s = self.tip_set[(g as usize).min(2)];
        }
        self.prog.run_down(&mut ws.sets);
        self.prog.run_acctran(&mut ws.sets);
    }

    /// Reconstruct one locus.  `tips` = genotype codes in tree tip id order;
    /// `out` (length [`Self::n_nodes`]) receives the value at every node
    /// (tips first); `NaN` = NA.  Tip values are the observed genotypes
    /// (`NaN` for NA tips when NA is a state).
    #[inline]
    pub fn reconstruct_column(&self, tips: &[u8], out: &mut [f64], ws: &mut AcctranWorkspace) {
        self.compute_sets(tips, ws);
        for (o, &s) in out.iter_mut().zip(&ws.sets[..self.prog.n_nodes]) {
            *o = self.value[(s & 7) as usize];
        }
    }

    /// Like [`Self::reconstruct_column`] with one-byte output codes:
    /// `0`, `1`, [`CODE_NA`] (= `data::NA`), [`CODE_HALF`], [`CODE_THIRD`]
    /// (decode with [`code_to_f64`]).  Hard values (`0/1/NA`) coincide with
    /// [`SnpMatrix`] codes.
    #[inline]
    pub fn reconstruct_column_codes(&self, tips: &[u8], out: &mut [u8], ws: &mut AcctranWorkspace) {
        self.compute_sets(tips, ws);
        for (o, &s) in out.iter_mut().zip(&ws.sets[..self.prog.n_nodes]) {
            *o = self.code[(s & 7) as usize];
        }
    }
}

/// `get.ancestral.pars(var = snps, tree, unique.cols = …)` for a genotype
/// matrix (rows matched to tips by label): values at all nodes for every
/// column, parallel over loci.  The state set is taken from the whole
/// matrix, as in R.
pub fn acctran_snps(snps: &SnpMatrix, tree: &Tree, mode: PolytomyMode) -> Result<RecMatrix> {
    acctran_snps_opts(snps, tree, mode, false)
}

/// [`acctran_snps`] with the `is.logical(snps)` switch of
/// [`Acctran::logical_output`].
pub fn acctran_snps_opts(
    snps: &SnpMatrix,
    tree: &Tree,
    mode: PolytomyMode,
    logical: bool,
) -> Result<RecMatrix> {
    let order = super::tip_row_order(tree, snps.row_names())?;
    let levels = SnpLevels::from_matrix(snps);
    let kern = Acctran::new(tree, levels, mode)?.logical_output(logical);
    let data = permute_rows(snps.as_slice(), snps.n_rows(), &order);
    let nt = kern.n_tips();
    let nn = kern.n_nodes();
    let mut out = vec![0.0f64; nn * snps.n_cols()];
    if nn > 0 {
        out.par_chunks_mut(nn).enumerate().for_each_init(
            || kern.workspace(),
            |ws, (j, o)| kern.reconstruct_column(&data[j * nt..(j + 1) * nt], o, ws),
        );
    }
    Ok(RecMatrix {
        n_nodes: nn,
        n_cols: snps.n_cols(),
        data: out,
    })
}

/// `get.ancestral.pars(var = phen, tree)` for a phenotype vector given **in
/// tree tip id order** (`phen` must have no `NaN`).
///
/// Returns the value at all nodes (tips first), `NaN` = NA:
/// binary phenotypes give `P(second level)` (`0`, `1`, or `0.5` for an
/// ambiguous node); phenotypes with more than two levels give the level if
/// the ACCTRAN set is a single state and `NA` otherwise.  A constant
/// phenotype returns that value everywhere.
///
/// R falls back to `pace(type = "MPR")` when ACCTRAN errors
/// ([`r_acctran_fails`]); MPR is not ported, ACCTRAN is used instead.
pub fn acctran_phen(values: &[f64], tree: &Tree, mode: PolytomyMode) -> Result<Vec<f64>> {
    if values.len() != tree.n_tips {
        return Err(Error::InvalidArgument(format!(
            "phenotype has {} values but the tree has {} tips",
            values.len(),
            tree.n_tips
        )));
    }
    if values.iter().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "missing phenotype values are not allowed in reconstruction".into(),
        ));
    }
    let mut levels: Vec<f64> = values.to_vec();
    levels.sort_by(|a, b| a.partial_cmp(b).unwrap());
    levels.dedup();
    let k = levels.len();
    let idx: Vec<usize> = values
        .iter()
        .map(|v| levels.partition_point(|l| l < v))
        .collect();
    let prog = program_for(tree, mode)?;
    let nn = prog.n_nodes;
    let mut sets = vec![0u8; prog.n_slots * k];
    for (i, &s) in idx.iter().enumerate() {
        sets[i * k + s] = 1;
    }
    run_generic(&prog, k, &mut sets);
    let mut out = Vec::with_capacity(nn);
    for node in 0..nn {
        let s = &sets[node * k..(node + 1) * k];
        let cnt: usize = s.iter().map(|&x| x as usize).sum();
        let v = if k == 2 {
            // column 2 of the normalised set matrix
            if cnt == 0 {
                f64::NAN
            } else {
                s[1] as f64 / cnt as f64
            }
        } else if cnt == 1 {
            levels[s.iter().position(|&x| x == 1).unwrap()]
        } else {
            f64::NAN
        };
        out.push(v);
    }
    Ok(out)
}

/// Generic (any number of states) down + ACCTRAN pass on 0/1 flag vectors,
/// `sets[node * k + state]`.
fn run_generic(prog: &Program, k: usize, sets: &mut [u8]) {
    sets[prog.n_tips * k..prog.n_slots * k].fill(0);
    let join = |sets: &mut [u8], dst: usize, a: usize, b: usize| {
        let any = (0..k).any(|s| sets[a * k + s] & sets[b * k + s] != 0);
        for s in 0..k {
            let (x, y) = (sets[a * k + s], sets[b * k + s]);
            sets[dst * k + s] = if any { x & y } else { x | y };
        }
    };
    for op in &prog.ops {
        match *op {
            Op::Pair { dst, a, b } => join(sets, dst as usize, a as usize, b as usize),
            Op::Single { dst, c } => join(sets, dst as usize, dst as usize, c as usize),
            Op::Vote { dst, start, len } => {
                let kids = &prog.kids[start as usize..(start + len) as usize];
                let mut cnt = vec![0u32; k];
                for &c in kids {
                    for s in 0..k {
                        cnt[s] += sets[c as usize * k + s] as u32;
                    }
                }
                let m = cnt.iter().copied().max().unwrap_or(0);
                for s in 0..k {
                    sets[dst as usize * k + s] = (m > 0 && cnt[s] == m) as u8;
                }
            }
        }
    }
    for &[p, c] in &prog.topdown {
        let (p, c) = (p as usize, c as usize);
        if (0..k).any(|s| sets[c * k + s] & sets[p * k + s] != 0) {
            for s in 0..k {
                sets[c * k + s] &= sets[p * k + s];
            }
        }
    }
}

/// Whether `tree` is binary in ape's sense (re-exported helper for callers
/// deciding about [`PolytomyMode`]).
pub fn is_binary(tree: &Tree) -> bool {
    is_binary_ape(tree)
}
