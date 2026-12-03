//! Continuous-trait ancestral reconstruction: port of
//! `phytools::fastAnc(tree, x)` (maximum-likelihood ancestral states under
//! Brownian motion, `asr(type = "ML", method = "continuous")` for a vector).
//!
//! # Equivalence with R's algorithm
//!
//! `fastAnc` re-roots the tree at each internal node `i`
//! (`ape::root.phylo`), resolves any polytomy **deterministically**
//! (`multi2di(random = FALSE)`, zero-length internal edges; there is no
//! random resolution in `fastAnc`, `ace(method = "pic")` or `pace`'s ML
//! sibling) and takes the root value of Felsenstein's contrasts algorithm
//! (`ape::pic`): the root estimate of two subtrees with estimates `x₁, x₂`
//! and (extended) edge lengths `ℓ₁, ℓ₂` is `(x₁ℓ₂ + x₂ℓ₁)/(ℓ₁+ℓ₂)`, and the
//! edge above a combined node is extended by `ℓ₁ℓ₂/(ℓ₁+ℓ₂)`.
//!
//! The estimate at `i` is therefore the precision-weighted mean over the
//! neighbours of `i` of the estimates of the subtrees seen from `i`, each
//! with variance (accumulated pruning variance + edge length).  This is what
//! the two-pass (down/up) message passing below computes in `O(n)` instead
//! of `O(n²)`; zero-length resolution edges inside a polytomy do not change
//! the value, a degree-2 root is suppressed when evaluating other nodes
//! (its two edge lengths add up) exactly as `collapse.singles` does.  The
//! result agrees with R to ~1e-12 on the fixtures
//! (`tests/asr_fixtures.rs`).
//!
//! Edge lengths must be strictly positive; treeWAS replaces lengths `<= 0`
//! by `1e-10` before calling `fastAnc` ([`super::front`] does the same).

use crate::error::{Error, Result};
use crate::tree::Tree;

/// `phytools::fastAnc(tree, x)`: ML ancestral values of all internal nodes
/// (node id order `n_tips..`), given tip values in tree tip id order.
pub fn fast_anc(tree: &Tree, tips: &[f64]) -> Result<Vec<f64>> {
    let nt = tree.n_tips;
    if tips.len() != nt {
        return Err(Error::InvalidArgument(format!(
            "{} tip values for a tree with {} tips",
            tips.len(),
            nt
        )));
    }
    if tips.iter().any(|v| v.is_nan()) {
        return Err(Error::InvalidData(
            "missing values are not allowed in fastAnc".into(),
        ));
    }
    if tree.edge_length.iter().any(|&l| l.is_nan() || l <= 0.0) {
        return Err(Error::InvalidTree(
            "fastAnc needs strictly positive edge lengths (treeWAS replaces <= 0 by 1e-10)".into(),
        ));
    }
    let nn = tree.n_nodes();
    let ch = tree.children();
    let mut len = vec![0.0f64; nn]; // length of the edge into each node
    for (e, &[_, c]) in tree.edge.iter().enumerate() {
        len[c as usize] = tree.edge_length[e];
    }
    let post: Vec<u32> = tree.postorder().collect();
    // down pass: estimate and pruning variance of every node's subtree
    let mut est = vec![0.0f64; nn];
    let mut var = vec![0.0f64; nn];
    est[..nt].copy_from_slice(tips);
    for &u in &post {
        let u = u as usize;
        if u < nt {
            continue;
        }
        let (mut s0, mut s1) = (0.0, 0.0);
        for &c in &ch[u] {
            let c = c as usize;
            let w = var[c] + len[c];
            s0 += 1.0 / w;
            s1 += est[c] / w;
        }
        est[u] = s1 / s0;
        var[u] = 1.0 / s0;
    }
    // up pass: message into each node from the rest of the tree
    let mut up_est = vec![0.0f64; nn];
    let mut up_w = vec![f64::INFINITY; nn]; // variance of the up message incl. edge
    let mut has_up = vec![false; nn];
    let mut out = vec![0.0f64; tree.n_node];
    for &u in post.iter().rev() {
        let u = u as usize;
        if u < nt {
            continue;
        }
        // final estimate at u
        let (mut s0, mut s1) = (0.0, 0.0);
        for &c in &ch[u] {
            let c = c as usize;
            let w = var[c] + len[c];
            s0 += 1.0 / w;
            s1 += est[c] / w;
        }
        if has_up[u] {
            s0 += 1.0 / up_w[u];
            s1 += up_est[u] / up_w[u];
        }
        out[u - nt] = s1 / s0;
        // messages to the internal children
        for &c in &ch[u] {
            let c = c as usize;
            if c < nt {
                continue;
            }
            let (mut e0, mut e1) = (0.0, 0.0);
            for &o in &ch[u] {
                let o = o as usize;
                if o == c {
                    continue;
                }
                let w = var[o] + len[o];
                e0 += 1.0 / w;
                e1 += est[o] / w;
            }
            if has_up[u] {
                e0 += 1.0 / up_w[u];
                e1 += up_est[u] / up_w[u];
            }
            if e0 > 0.0 {
                up_est[c] = e1 / e0;
                up_w[c] = 1.0 / e0 + len[c];
                has_up[c] = true;
            }
        }
    }
    Ok(out)
}
