//! Discrete maximum-likelihood reconstruction: port of
//! `phangorn::ancestral.pml(pml(tree, phyDat), type = "ml", return = "phyDat")`
//! as used by treeWAS' `asr(type = "ML", method = "discrete")`.
//!
//! # The model (phangorn 2.12.1, defaults, nothing optimised)
//!
//! `pml(tree, data)` with `type = "USER"` data of `k` levels:
//! `bf = 1/k` for every state, `Q = rep(1, k(k-1)/2)`, one rate category
//! (`k = 1`, `shape = 1`, `rate = 1`, `inv = 0`).  After `edQt`'s scaling
//! (expected rate one substitution per unit time) this is the symmetric
//! `k`-state model with
//!
//! ```text
//! P_ii(t) = 1/k + (k-1)/k · e^{-λt},   P_ij(t) = (1 - e^{-λt})/k,   λ = k/(k-1).
//! ```
//!
//! The transition matrices are computed in this closed form (with
//! `expm1`, so tiny branch lengths such as treeWAS' `1e-10` replacement are
//! accurate to machine precision; R's eigen-decomposition has ~1e-6
//! relative noise on such entries).
//!
//! # What "ml" computes
//!
//! `ancestral.pml` computes, without any re-rooting, the bottom-up
//! conditional likelihoods `L` (`LogLik2`; the root and every internal node
//! multiply the messages of all its children, so multifurcations are handled
//! natively, there is **no** `multi2di` here), then walks the edges top-down
//! and sets `D_c = ((D_p / (L_c P)) P) ∘ L_c` (the full partial likelihood of
//! the node given all data).  For type `"ml"` there is no prior multiplication
//! by `bf`; the row is normalised to sum to one, and the hard state is
//! `pos[max.col(prob)]`.  Sites whose tips are all identical keep the tip
//! state at every node (`identical_sites`).
//!
//! # Underflow (deviation from R on huge trees)
//!
//! R never rescales, so on trees of ~1,500+ tips its likelihoods underflow to
//! zero and the result is `NA`.  Here rows are rescaled by exact powers of
//! two when they get small (see `rescale`); nothing changes where R is valid.
//!
//! # Tie breaking (deviation from R)
//!
//! `max.col` defaults to `ties.method = "random"`: a state counts as tied
//! with the running maximum if it is within `1e-5 · max|x|` of it, and each
//! tie draws one `unif_rand()` (reservoir sampling), so exact ties (e.g. the
//! root of a symmetric cherry pair) make R's result depend on the RNG state
//! at that moment.  The default here is [`TieBreak::First`]: the same
//! tolerance decides what is a tie but the *first* state in level order wins
//! (deterministic, RNG free).  [`TieBreak::Random`] replays R's
//! reservoir sampling; the R draw order is node by node in
//! `unique(parent)` order of the postorder edge matrix, sites (unique
//! patterns in first-occurrence order) within a node, which is reproduced.
//!
//! # NA and levels
//!
//! As in R the levels are those of the whole matrix: `NA` is a real third
//! state (`bf = 1/3`) whenever it occurs anywhere; a hard `NA` result
//! (state NA, or a NaN probability row) is returned as `NaN`.  Fewer than two
//! states cannot be fitted (R fails, `edQt` divides by zero): an error is
//! returned.

use std::collections::HashMap;
use std::sync::Mutex;

use rayon::prelude::*;

use super::program::pruningwise_then_postorder;
use super::{RecMatrix, SnpLevels, permute_rows};
use crate::data::SnpMatrix;
use crate::error::{Error, Result};
use crate::rng::RRng;
use crate::tree::Tree;

const RELTOL: f64 = 1e-5;
const TIE: u8 = 255;
const NA_STATE: u8 = 254;

/// How equally likely states are resolved (see the module docs).
#[derive(Default)]
pub enum TieBreak<'a> {
    /// First maximum in level order, with R's `max.col` tolerance
    /// (deterministic default).
    #[default]
    First,
    /// R's `max.col(ties.method = "random")` using the given RNG stream.
    Random(&'a mut RRng),
}

/// `max.col`'s tie handling without randomness: `(chosen, has_tie)`;
/// `chosen` is `None` for rows containing NaN; `has_tie` is `true` if R
/// would draw at least one random number for the row (any tie event, even
/// one later superseded by a larger value).
fn max_col_det(row: &[f64]) -> (Option<usize>, bool) {
    let mut large = 0.0f64;
    for &a in row {
        if a.is_nan() {
            return (None, false);
        }
        if a.is_finite() {
            large = large.max(a.abs());
        }
    }
    let tol = RELTOL * large;
    let mut m = 0;
    let mut a = row[0];
    let mut tie = false;
    for (c, &b) in row.iter().enumerate().skip(1) {
        if b > a + tol {
            a = b;
            m = c;
        } else if b >= a - tol {
            tie = true;
        }
    }
    (Some(m), tie)
}

/// `R_max_col` with `ties.method = "random"` for one row without NaN.
fn max_col_random(row: &[f64], rng: &mut RRng) -> usize {
    let mut large = 0.0f64;
    for &a in row {
        if a.is_finite() {
            large = large.max(a.abs());
        }
    }
    let tol = RELTOL * large;
    let mut m = 0;
    let mut a = row[0];
    let mut ntie = 1.0f64;
    for (c, &b) in row.iter().enumerate().skip(1) {
        if b > a + tol {
            a = b;
            m = c;
            ntie = 1.0;
        } else if b >= a - tol {
            ntie += 1.0;
            if ntie * rng.unif_rand() < 1.0 {
                m = c;
            }
        }
    }
    m
}

/// Transition probabilities of the default `k`-state model for branch
/// length `t`: `(P_ii, P_ij)`.
#[inline]
fn p_entries(k: usize, t: f64) -> (f64, f64) {
    let kf = k as f64;
    let lambda = kf / (kf - 1.0);
    let em1 = (-lambda * t).exp_m1(); // e^{-λt} - 1
    let e = 1.0 + em1;
    let off = -em1 / kf;
    let diag = 1.0 / kf + (kf - 1.0) / kf * e;
    (diag, off)
}

/// Row maxima below this are scaled back up (see [`rescale`]).
const RESCALE_BELOW: f64 = 1.0 / (1u128 << 100) as f64; // 2^-100
/// Exact power-of-two scale factor.
const RESCALE_BY: f64 = (1u128 << 100) as f64; // 2^100

/// Guards a conditional-likelihood row against underflow.
///
/// R (`phangorn::LogLik2`) multiplies the messages without any scaling, so
/// on trees with ~1,500+ tips the row underflows to exactly zero and the
/// reconstruction becomes `NA`.  Here a row whose maximum falls below
/// `2^-100` is multiplied by `2^100`, which is exact in binary floating
/// point.  A common factor on `L_c` cancels in the top-down step
/// `((D_p / (L_c P)) P) ∘ L_c` and in the final row normalisation, so the
/// posteriors are unchanged; rows that never get small (every R fixture)
/// are not touched at all, so they stay bit-identical to the unscaled
/// computation (and to R).
#[inline]
fn rescale(row: &mut [f64]) {
    let mut max = 0.0f64;
    for &x in row.iter() {
        max = max.max(x);
    }
    if max > 0.0 {
        // loop: a row can be more than 2^100 below the threshold (branch
        // lengths < 1e-31), one multiplication would not be enough
        while max < RESCALE_BELOW {
            for x in row.iter_mut() {
                *x *= RESCALE_BY;
            }
            max *= RESCALE_BY;
        }
    }
}

/// Compiled model for a fixed tree and number of states.
struct MlModel {
    n_tips: usize,
    n_nodes: usize,
    k: usize,
    /// postorder edges `(parent, child)`
    edges: Vec<[u32; 2]>,
    /// `(P_ii, P_ij)` per edge
    p: Vec<(f64, f64)>,
    /// internal nodes in `unique(parent)` order of the postorder edges
    int_order: Vec<u32>,
    /// rank of each internal node within `int_order` (by node id − n_tips)
    rank: Vec<u32>,
}

struct MlWs {
    l: Vec<f64>,
    d: Vec<f64>,
    t: Vec<f64>,
    post: Vec<f64>,
}

impl MlModel {
    fn new(tree: &Tree, k: usize) -> Result<MlModel> {
        if k < 2 {
            return Err(Error::InvalidData(
                "ML reconstruction needs at least two states".into(),
            ));
        }
        if k > super::front::ML_MAX_STATES {
            return Err(Error::InvalidData(format!(
                "ML reconstruction supports at most {} states, but the phenotype has {k} \
                 (a discrete phenotype with more than 75 % unique values is reconstructed \
                 by ML, as in R); use phen_type = continuous or a rank transform instead",
                super::front::ML_MAX_STATES
            )));
        }
        let mut t = pruningwise_then_postorder(tree)?;
        // asr(): replace edge lengths <= 0 by 1e-10 (only if any is <= 0)
        if t.edge_length.iter().any(|&x| x <= 0.0) {
            for x in t.edge_length.iter_mut() {
                if *x <= 0.0 {
                    *x = 1e-10;
                }
            }
        }
        let n_tips = t.n_tips;
        let mut int_order = Vec::with_capacity(t.n_node);
        let mut rank = vec![u32::MAX; t.n_node];
        for e in &t.edge {
            let r = (e[0] as usize) - n_tips;
            if rank[r] == u32::MAX {
                rank[r] = int_order.len() as u32;
                int_order.push(e[0]);
            }
        }
        let p = t.edge_length.iter().map(|&len| p_entries(k, len)).collect();
        Ok(MlModel {
            n_tips,
            n_nodes: t.n_nodes(),
            k,
            edges: t.edge.clone(),
            p,
            int_order,
            rank,
        })
    }

    fn ws(&self) -> MlWs {
        MlWs {
            l: vec![0.0; self.n_nodes * self.k],
            d: vec![0.0; self.n_nodes * self.k],
            t: vec![0.0; self.k],
            post: vec![0.0; self.int_order.len() * self.k],
        }
    }

    /// Normalised conditional probabilities of every internal node
    /// (`ws.post`, node-id order of internal nodes) for one site whose tip
    /// states are `codes`.
    fn posterior(&self, codes: &[u8], ws: &mut MlWs) {
        let k = self.k;
        let nt = self.n_tips;
        // bottom-up
        for node in nt..self.n_nodes {
            ws.l[node * k..(node + 1) * k].fill(1.0);
        }
        for (ei, &[p, c]) in self.edges.iter().enumerate() {
            let (p, c) = (p as usize, c as usize);
            let (d, o) = self.p[ei];
            if c < nt {
                let st = codes[c] as usize;
                for s in 0..k {
                    ws.l[p * k + s] *= if s == st { d } else { o };
                }
                rescale(&mut ws.l[p * k..(p + 1) * k]);
            } else {
                for j in 0..k {
                    let mut acc = d * ws.l[c * k + j];
                    for s in 0..k {
                        if s != j {
                            acc += o * ws.l[c * k + s];
                        }
                    }
                    ws.t[j] = acc;
                }
                for j in 0..k {
                    ws.l[p * k + j] *= ws.t[j];
                }
                rescale(&mut ws.l[p * k..(p + 1) * k]);
            }
        }
        // top-down
        let root = nt;
        let (lo, hi) = (root * k, (root + 1) * k);
        let (l, d) = (&ws.l, &mut ws.d);
        d[lo..hi].copy_from_slice(&l[lo..hi]);
        for (ei, &[p, c]) in self.edges.iter().enumerate().rev() {
            let (p, c) = (p as usize, c as usize);
            if c < nt {
                continue;
            }
            // m_c = L_c P  (message of the child through the edge)
            // t = D_p / m_c ; D_c = (t P) * L_c
            let (dd, oo) = self.p[ei];
            for s in 0..k {
                let mut m = dd * ws.l[c * k + s];
                for j in 0..k {
                    if j != s {
                        m += oo * ws.l[c * k + j];
                    }
                }
                ws.t[s] = ws.d[p * k + s] / m;
            }
            for j in 0..k {
                let mut acc = dd * ws.t[j];
                // index loop kept as in the ported source (phangorn); `s != j` needs the index
                #[allow(clippy::needless_range_loop)]
                for s in 0..k {
                    if s != j {
                        acc += oo * ws.t[s];
                    }
                }
                ws.d[c * k + j] = acc * ws.l[c * k + j];
            }
        }
        // posteriors
        for node in nt..self.n_nodes {
            let r = (node - nt) * k;
            let row = &ws.d[node * k..(node + 1) * k];
            let sum: f64 = row.iter().sum();
            for (dst, &x) in ws.post[r..r + k].iter_mut().zip(row) {
                *dst = x / sum;
            }
        }
    }
}

/// Hard-state result: `states[site * n_nodes + node]`, state index
/// (0-based level) or `NA_STATE`.
fn ml_hard_states(
    model: &MlModel,
    codes: &[u8],
    n_sites: usize,
    tie: TieBreak<'_>,
    track: bool,
) -> (Vec<u8>, Vec<bool>) {
    let nt = model.n_tips;
    let nn = model.n_nodes;
    let n_int = model.int_order.len();
    let k = model.k;
    let random = matches!(tie, TieBreak::Random(_));
    // phase 1: per site classification (parallel)
    let mut cls = vec![0u8; n_sites * n_int];
    let ties: Mutex<Vec<(u32, u32, Vec<f64>)>> = Mutex::new(Vec::new());
    if n_int > 0 {
        cls.par_chunks_mut(n_int).enumerate().for_each_init(
            || model.ws(),
            |ws, (site, out)| {
                model.posterior(&codes[site * nt..(site + 1) * nt], ws);
                for (r, &node) in model.int_order.iter().enumerate() {
                    let row = &ws.post[(node as usize - nt) * k..(node as usize - nt + 1) * k];
                    let (m, has_tie) = max_col_det(row);
                    out[r] = match m {
                        None => NA_STATE,
                        Some(m) if has_tie && (random || track) => {
                            ties.lock()
                                .unwrap()
                                .push((r as u32, site as u32, row.to_vec()));
                            if random { TIE } else { m as u8 }
                        }
                        Some(m) => m as u8,
                    };
                }
            },
        );
    }
    // phase 2: replay R's random tie draws in node-major order
    let mut ties = ties.into_inner().unwrap();
    ties.sort_by_key(|t| (t.0, t.1));
    let mut mask = Vec::new();
    if track {
        mask = vec![false; n_sites * nn];
        for (r, site, _) in &ties {
            let node = model.int_order[*r as usize] as usize;
            mask[*site as usize * nn + node] = true;
        }
    }
    if let TieBreak::Random(rng) = tie {
        for (r, site, row) in ties {
            let m = max_col_random(&row, rng);
            cls[site as usize * n_int + r as usize] = m as u8;
        }
    }
    // assemble per node
    let mut states = vec![0u8; n_sites * nn];
    for site in 0..n_sites {
        let tips = &codes[site * nt..(site + 1) * nt];
        let constant = tips.iter().all(|&c| c == tips[0]);
        let dst = &mut states[site * nn..(site + 1) * nn];
        dst[..nt].copy_from_slice(tips);
        if constant && track {
            mask[site * nn..(site + 1) * nn].fill(false);
        }
        for node in nt..nn {
            dst[node] = if constant {
                tips[0]
            } else {
                cls[site * n_int + model.rank[node - nt] as usize]
            };
        }
    }
    (states, mask)
}

/// Marginal posterior probabilities `ancestral.pml(type = "ml", return =
/// "prob")` of the internal nodes (normalised, no prior): layout
/// `[((node - n_tips) * n_sites + site) * k + state]`.  `codes` are state
/// indices per tip, site-major (`site * n_tips + tip`, tip id order).
/// Mainly for validation.
pub fn ml_posteriors(tree: &Tree, codes: &[u8], n_sites: usize, k: usize) -> Result<Vec<f64>> {
    let model = MlModel::new(tree, k)?;
    let nt = model.n_tips;
    if codes.len() != n_sites * nt {
        return Err(Error::InvalidArgument("codes have the wrong length".into()));
    }
    let n_node = model.n_nodes - nt;
    let mut out = vec![0.0; n_node * n_sites * k];
    let mut ws = model.ws();
    for site in 0..n_sites {
        model.posterior(&codes[site * nt..(site + 1) * nt], &mut ws);
        for nd in 0..n_node {
            let dst = (nd * n_sites + site) * k;
            out[dst..dst + k].copy_from_slice(&ws.post[nd * k..(nd + 1) * k]);
        }
    }
    Ok(out)
}

/// `asr(var = snps, tree, type = "ML", method = "discrete")` for a genotype
/// matrix: hard ML states (`0`, `1`, `NaN` = NA) at all nodes for every
/// column.  Rows are matched to tips by label, identical columns are
/// reconstructed once (in first-occurrence order, which is R's phyDat site
/// order and fixes the random-draw order).  `levels` come from the whole
/// matrix.
pub fn ml_snps(snps: &SnpMatrix, tree: &Tree, tie: TieBreak<'_>) -> Result<RecMatrix> {
    ml_snps_with_ties(snps, tree, tie).map(|r| r.0)
}

/// [`ml_snps`] that also reports which cells were decided by a tie
/// (`max.col` tolerance, see the module docs): a mask with the layout of the
/// result (`node + n_nodes * column`).  Cells of constant columns are never
/// reported (their value is the tip state regardless of ties).
pub fn ml_snps_with_ties(
    snps: &SnpMatrix,
    tree: &Tree,
    tie: TieBreak<'_>,
) -> Result<(RecMatrix, Vec<bool>)> {
    let order = super::tip_row_order(tree, snps.row_names())?;
    let levels = SnpLevels::from_matrix(snps);
    let tipdata = permute_rows(snps.as_slice(), snps.n_rows(), &order);
    ml_tips_with_ties(&tipdata, snps.n_cols(), tree, levels, tie)
}

/// [`ml_snps`] for genotype columns that are already in tree tip id order
/// (`tips[j * n_tips + i]`, `n_cols` columns) with the state set `levels`
/// given explicitly instead of derived from the data.
///
/// This is what a streaming caller needs: R fixes the levels (and with them
/// the number of states of the model) for a whole matrix, so reconstructing
/// it in column chunks must not re-derive them per chunk.
pub fn ml_tips(
    tips: &[u8],
    n_cols: usize,
    tree: &Tree,
    levels: SnpLevels,
    tie: TieBreak<'_>,
) -> Result<RecMatrix> {
    ml_tips_with_ties(tips, n_cols, tree, levels, tie).map(|r| r.0)
}

fn ml_tips_with_ties(
    tipdata: &[u8],
    n_cols: usize,
    tree: &Tree,
    levels: SnpLevels,
    tie: TieBreak<'_>,
) -> Result<(RecMatrix, Vec<bool>)> {
    let k = levels.n_states();
    let model = MlModel::new(tree, k)?;
    let nt = model.n_tips;
    let nn = model.n_nodes;
    if tipdata.len() != nt * n_cols {
        return Err(Error::InvalidArgument(
            "tip genotype block has the wrong size".into(),
        ));
    }
    // unique columns in first-occurrence order
    let mut index = Vec::with_capacity(n_cols);
    let mut uniq: Vec<usize> = Vec::new();
    {
        let mut map: HashMap<&[u8], usize> = HashMap::new();
        for j in 0..n_cols {
            let col = &tipdata[j * nt..(j + 1) * nt];
            let id = *map.entry(col).or_insert_with(|| {
                uniq.push(j);
                uniq.len() - 1
            });
            index.push(id);
        }
    }
    let mut codes = Vec::with_capacity(uniq.len() * nt);
    for &j in &uniq {
        codes.extend(
            tipdata[j * nt..(j + 1) * nt]
                .iter()
                .map(|&g| levels.index_of(g) as u8),
        );
    }
    let (states, mask) = ml_hard_states(&model, &codes, uniq.len(), tie, true);
    let val: Vec<f64> = (0..k).map(|i| levels.value_of(i)).collect();
    let mut data = vec![0.0f64; nn * n_cols];
    data.par_chunks_mut(nn.max(1))
        .zip(index.par_iter())
        .for_each(|(dst, &u)| {
            let src = &states[u * nn..(u + 1) * nn];
            for (d, &s) in dst.iter_mut().zip(src) {
                *d = if (s as usize) < k {
                    val[s as usize]
                } else {
                    f64::NAN
                };
            }
        });
    let mut tied = vec![false; nn * n_cols];
    for (j, &u) in index.iter().enumerate() {
        for node in 0..nn {
            tied[j * nn + node] = mask[u * nn + node];
        }
    }
    Ok((
        RecMatrix {
            n_nodes: nn,
            n_cols,
            data,
        },
        tied,
    ))
}

/// `asr(var = phen, tree, type = "ML", method = "discrete")` for a
/// phenotype vector given in tree tip id order (levels = sorted unique
/// values, any number ≥ 2).  Returns the state at all nodes (tips = the
/// observed values); `NaN` = NA.
pub fn ml_phen_discrete(values: &[f64], tree: &Tree, tie: TieBreak<'_>) -> Result<Vec<f64>> {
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
    let model = MlModel::new(tree, k)?;
    let codes: Vec<u8> = values
        .iter()
        .map(|v| levels.partition_point(|l| l < v) as u8)
        .collect();
    let (states, _) = ml_hard_states(&model, &codes, 1, tie, false);
    Ok(states
        .iter()
        .map(|&s| {
            if (s as usize) < k {
                levels[s as usize]
            } else {
                f64::NAN
            }
        })
        .collect())
}
