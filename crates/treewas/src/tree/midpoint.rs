//! Port of `phangorn::midpoint.phylo` and the `ape::root` / `phangorn::reroot`
//! calls it makes (see [`super::Tree::midpoint`]).
//!
//! All node ids are 0-based here (R id minus one); the arithmetic mirrors the
//! R source line by line so that the resulting edge order and node numbering
//! are identical.

use std::collections::HashMap;

use super::{NO_PARENT, Order, Tree, reorder_rcpp};
use crate::error::{Error, Result};

fn first_max(v: &[f64]) -> usize {
    // R's which.max: first index of the maximum, NaN ignored
    let mut best = 0usize;
    let mut bv = f64::NEG_INFINITY;
    for (i, &x) in v.iter().enumerate() {
        if x > bv {
            bv = x;
            best = i;
        }
    }
    best
}

pub(super) fn midpoint(tree: &Tree) -> Result<Tree> {
    let n = tree.n_tips;
    if n < 3 {
        return Err(Error::InvalidTree(
            "midpoint rooting needs at least 3 tips".into(),
        ));
    }
    if tree.is_rooted() {
        return Err(Error::InvalidTree(
            "midpoint() is only implemented for unrooted trees (root with >= 3 children, no root.edge)"
                .into(),
        ));
    }
    if tree.edge_length.iter().any(|l| l.is_nan()) {
        return Err(Error::InvalidTree("tree needs edge lengths".into()));
    }

    // maxD1 <- node2root(tree)[1:nTips]; ind <- which.max(maxD1)
    let dist = tree.root_distances();
    let ind = first_max(&dist[..n]);
    let parent = tree.parents();
    let tmproot = parent[ind] as usize;
    let mut t = root_node(tree, tmproot)?;

    // el <- numeric(max(edge)); el[edge[,2]] <- edge.length; maxdm <- el[ind]
    let ind_row = t
        .edge
        .iter()
        .position(|e| e[1] as usize == ind)
        .ok_or_else(|| Error::InvalidTree("tip without edge".into()))?;
    let maxdm0 = t.edge_length[ind_row];
    t.edge_length[ind_row] = 0.0;
    let maxd1 = t.root_distances();
    t.edge_length[ind_row] = maxdm0;
    let ind2 = first_max(&maxd1[..n]);
    let maxdm = maxdm0 + maxd1[ind2];

    let rn = t.n_nodes() as u32;
    let mut edge = t.edge.clone();
    let mut el = t.edge_length.clone();
    let left = ind_row;
    // tmp <- c(ind[2], Ancestors(tree, ind[2], "all") minus the root)
    let par = t.parents();
    let mut tmp = vec![ind2 as u32];
    let mut v = par[ind2];
    while v != NO_PARENT && v != t.root() {
        tmp.push(v);
        v = par[v as usize];
    }
    let right: Vec<usize> = tmp
        .iter()
        .map(|&x| {
            edge.iter()
                .position(|e| e[1] == x)
                .ok_or_else(|| Error::InvalidTree("broken path to root".into()))
        })
        .collect::<Result<_>>()?;
    let half = maxdm / 2.0;
    if el[left] >= half {
        edge.push([rn, ind as u32]);
        edge[left][1] = rn;
        el[left] -= half;
        el.push(half);
    } else {
        let mut acc = 0.0;
        let mut found = None;
        for (k, &r) in right.iter().enumerate() {
            acc += el[r];
            if acc > half {
                found = Some((k, acc));
                break;
            }
        }
        let (k, sel) = found
            .ok_or_else(|| Error::InvalidTree("midpoint not located on the diameter".into()))?;
        edge.push([rn, tmp[k]]);
        edge[right[k]][1] = rn;
        let eltmp = sel - half;
        el.push(el[right[k]] - eltmp);
        el[right[k]] = eltmp;
    }
    t.edge = edge;
    t.edge_length = el;
    t.n_node += 1;
    t.order = Order::Unspecified;
    let mut t = reroot(t, rn as usize)?;
    t.order = Order::Unspecified;
    t.reorder(Order::Cladewise)?;
    t.node_label = None;
    if let Some(old) = &tree.node_label {
        t.node_label = Some(support_labels(&t, tree, old));
    }
    Ok(t)
}

/// Port of `ape::root.phylo(phy, node = newroot)` with `resolve.root = FALSE`
/// for a root of degree >= 3 (no root edge fusing needed).
fn root_node(tree: &Tree, newroot: usize) -> Result<Tree> {
    let mut phy = tree.clone();
    phy.reorder(Order::Cladewise)?;
    let n = phy.n_tips;
    let root = n;
    if phy.out_degree()[root] == 2 {
        return Err(Error::InvalidTree(
            "root with two children not supported by root_node".into(),
        ));
    }
    if newroot == root {
        return Ok(phy);
    }
    phy.root_edge = None;
    let nedge = phy.edge.len();
    let e1: Vec<usize> = phy.edge.iter().map(|e| e[0] as usize).collect();
    let e2: Vec<usize> = phy.edge.iter().map(|e| e[1] as usize).collect();
    let mut inv = vec![false; nedge];
    let w = e2
        .iter()
        .position(|&c| c == newroot)
        .ok_or_else(|| Error::InvalidTree("node not in tree".into()))?;
    let mut nod = e1[w];
    let mut i = w;
    if nod != root {
        inv[w] = true;
        let mut k = w as isize - 1;
        loop {
            if k < 0 {
                return Err(Error::InvalidTree(
                    "edges are not in cladewise order".into(),
                ));
            }
            let ku = k as usize;
            if e2[ku] == nod {
                if e1[ku] == root {
                    i = ku;
                    break;
                }
                inv[ku] = true;
                nod = e1[ku];
            }
            k -= 1;
        }
    }
    inv[i] = true;
    for (r, e) in phy.edge.iter_mut().enumerate() {
        if inv[r] {
            e.swap(0, 1);
        }
    }
    // renumber nodes so that they conform to the "phylo" format
    let total = phy.n_nodes();
    let mut new_nb = vec![0usize; total];
    new_nb[newroot] = n;
    let mut sec: Vec<usize> = phy
        .edge
        .iter()
        .map(|e| e[1] as usize)
        .filter(|&c| c >= n)
        .collect();
    sec.sort_unstable();
    for (k, &c) in sec.iter().enumerate() {
        new_nb[c] = n + 1 + k;
    }
    for e in phy.edge.iter_mut() {
        if e[1] as usize >= n {
            e[1] = new_nb[e[1] as usize] as u32;
        }
        e[0] = new_nb[e[0] as usize] as u32;
    }
    if let Some(nl) = &phy.node_label {
        let mut out = vec![String::new(); nl.len()];
        for j in 0..nl.len() {
            out[new_nb[n + j] - n] = nl[j].clone();
        }
        phy.node_label = Some(out);
    }
    phy.order = Order::Unspecified;
    phy.reorder(Order::Cladewise)?;
    Ok(phy)
}

/// Port of `phangorn::reroot(tree, node, switch_root = TRUE)`.
fn reroot(mut tree: Tree, node: usize) -> Result<Tree> {
    let n = tree.n_tips;
    let root = n;
    if node == root {
        tree.reorder(Order::Postorder)?;
        return Ok(tree);
    }
    let parent = tree.parents();
    // anc <- Ancestors(tree, node, "all"); path nodes without the root
    let mut path = vec![node as u32];
    let mut v = parent[node];
    while v != NO_PARENT && v as usize != root {
        path.push(v);
        v = parent[v as usize];
    }
    let rows: Vec<usize> = path
        .iter()
        .map(|&x| {
            tree.edge
                .iter()
                .position(|e| e[1] == x)
                .ok_or_else(|| Error::InvalidTree("broken path to root".into()))
        })
        .collect::<Result<_>>()?;
    for &r in &rows {
        tree.edge[r].swap(0, 1);
    }
    let neworder = reorder_rcpp(&tree.edge, n, node, false);
    let edge: Vec<[u32; 2]> = neworder.iter().map(|&i| tree.edge[i]).collect();
    let el: Vec<f64> = neworder.iter().map(|&i| tree.edge_length[i]).collect();
    tree.edge = edge;
    tree.edge_length = el;
    for e in tree.edge.iter_mut() {
        for x in e.iter_mut() {
            if *x as usize == root {
                *x = node as u32;
            } else if *x as usize == node {
                *x = root as u32;
            }
        }
    }
    tree.order = Order::Postorder;
    if let Some(nl) = &mut tree.node_label {
        // midpoint swaps label[1] and label[rn - nTips]; the label vector
        // grows by one (new entry gets R's NA -> "").
        nl.push(String::new());
        let last = nl.len() - 1;
        let tmp = std::mem::take(&mut nl[0]);
        nl[0] = String::new();
        nl[last] = tmp;
    }
    tree.validate()?;
    tree.collapse_singles()?;
    Ok(tree)
}

/// Tip-set key of a split: canonical (smaller) side as a bitset, ties by the
/// side containing tip 0.  Mirrors the unrooted split identity that
/// `SHORTwise` + `match` implement.
fn split_keys(t: &Tree) -> Vec<Vec<u64>> {
    let n = t.n_tips;
    let words = n.div_ceil(64);
    let mut sets = vec![vec![0u64; words]; t.n_nodes()];
    for (i, s) in sets.iter_mut().enumerate().take(n) {
        s[i / 64] |= 1 << (i % 64);
    }
    let parent = t.parents();
    for v in t.postorder() {
        let p = parent[v as usize];
        if p != NO_PARENT {
            let child = sets[v as usize].clone();
            for (a, b) in sets[p as usize].iter_mut().zip(child) {
                *a |= b;
            }
        }
    }
    sets.into_iter()
        .map(|s| {
            let c: usize = s.iter().map(|w| w.count_ones() as usize).sum();
            let complement = |s: &[u64]| -> Vec<u64> {
                let mut r: Vec<u64> = s.iter().map(|w| !w).collect();
                if n % 64 != 0 {
                    if let Some(l) = r.last_mut() {
                        *l &= (1u64 << (n % 64)) - 1;
                    }
                }
                r
            };
            if c * 2 > n || (c * 2 == n && s[0] & 1 == 0) {
                complement(&s)
            } else {
                s
            }
        })
        .collect()
}

fn popcount(s: &[u64]) -> usize {
    s.iter().map(|w| w.count_ones() as usize).sum()
}

/// `addConfidences.phylo(new, old)` with character labels: every internal
/// node of `new` gets the label of the first node of `old` that induces the
/// same unrooted split; trivial splits (one tip or all but one) and
/// unmatched splits get `NA`, rendered as the string `"NA"`.
fn support_labels(new: &Tree, old: &Tree, old_labels: &[String]) -> Vec<String> {
    let n = new.n_tips;
    let old_keys = split_keys(old);
    let mut first: HashMap<&[u64], usize> = HashMap::new();
    for (i, k) in old_keys.iter().enumerate() {
        first.entry(k.as_slice()).or_insert(i);
    }
    let new_keys = split_keys(new);
    (0..new.n_node)
        .map(|j| {
            let k = &new_keys[n + j];
            let l = popcount(k);
            if l == 1 || l + 1 == n || l == n {
                return "NA".to_string();
            }
            match first.get(k.as_slice()) {
                Some(&i) if i >= old.n_tips => old_labels[i - old.n_tips].clone(),
                _ => "NA".to_string(),
            }
        })
        .collect()
}
