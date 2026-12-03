//! Verbatim copies of the v1.1.0 implementations (quadratic algorithms) used
//! as references by the equivalence tests in `tree/equiv_tests.rs`.
#![allow(clippy::all)]

use std::collections::HashMap;

use super::midpoint::{first_max, root_node};
use super::{NO_PARENT, Order, Tree, reorder_rcpp};
#[allow(unused_imports)]
use super::midpoint::*;
use crate::error::{Error, Result};

pub fn collapse_singles_legacy(this: &mut Tree) -> Result<()> {
    let n = this.n_tips;
    this.reorder(Order::Cladewise)?;
    let total = this.n_nodes();
    let mut e1: Vec<usize> = this.edge.iter().map(|e| e[0] as usize).collect();
    let mut e2: Vec<usize> = this.edge.iter().map(|e| e[1] as usize).collect();
    let mut el = this.edge_length.clone();

    let mut tab = vec![0usize; total];
    for &p in &e1 {
        tab[p] += 1;
    }
    if tab[n..].iter().all(|&t| t > 1) {
        return Ok(());
    }
    // strip single-child nodes from the top
    let mut root = n;
    while tab[root] == 1 {
        let i = e1
            .iter()
            .position(|&p| p == root)
            .ok_or_else(|| Error::InvalidTree("inconsistent root".into()))?;
        root = e2[i];
        el.remove(i);
        e1.remove(i);
        e2.remove(i);
    }
    let mut tab2 = vec![0usize; total];
    for &p in &e1 {
        tab2[p] += 1;
    }
    let singles: Vec<usize> = (0..total).filter(|&v| tab2[v] == 1).collect();
    if !singles.is_empty() {
        let mut ii: Vec<usize> = singles
            .iter()
            .map(|&s| e1.iter().position(|&p| p == s).unwrap_or(usize::MAX))
            .collect();
        ii.sort_unstable_by(|a, b| b.cmp(a));
        let mut jj = Vec::with_capacity(ii.len());
        for &i in &ii {
            let node = e1[i];
            jj.push(
                e2.iter()
                    .position(|&c| c == node)
                    .ok_or_else(|| Error::InvalidTree("singleton without parent".into()))?,
            );
        }
        for k in 0..singles.len() {
            e2[jj[k]] = e2[ii[k]];
            el[jj[k]] += el[ii[k]];
        }
        // remove rows ii (descending order keeps indices valid)
        for &i in &ii {
            e1.remove(i);
            e2.remove(i);
            el.remove(i);
        }
    }
    let n_node = e1.len() + 1 - n;
    // `oldnodes <- unique(e1)`
    let mut oldnodes: Vec<usize> = Vec::new();
    {
        let mut seen = vec![false; total];
        for &p in &e1 {
            if !seen[p] {
                seen[p] = true;
                oldnodes.push(p);
            }
        }
    }
    if let Some(nl) = &this.node_label {
        let mut out = Vec::with_capacity(oldnodes.len());
        for &o in &oldnodes {
            out.push(nl.get(o - n).cloned().unwrap_or_default());
        }
        this.node_label = Some(out);
    }
    let mut new_nb = vec![0usize; total];
    new_nb[root] = n;
    let mut next = n + 1;
    for c in e2.iter_mut() {
        if *c >= n {
            new_nb[*c] = next;
            *c = next;
            next += 1;
        }
    }
    for p in e1.iter_mut() {
        *p = new_nb[*p];
    }
    this.edge = e1
        .iter()
        .zip(&e2)
        .map(|(&a, &b)| [a as u32, b as u32])
        .collect();
    this.edge_length = el;
    this.n_node = n_node;
    Ok(())
}


pub fn drop_tips_legacy<S: AsRef<str>>(this: &Tree, labels: &[S]) -> Result<Tree> {
    let n = this.n_tips;
    let drop: std::collections::HashSet<&str> = labels.iter().map(|s| s.as_ref()).collect();
    let tip: Vec<usize> = (0..n)
        .filter(|&i| drop.contains(this.tip_label[i].as_str()))
        .collect();
    if tip.is_empty() {
        return Ok(this.clone());
    }
    if tip.len() + 1 >= n {
        return Err(Error::InvalidTree(format!(
            "dropping {} of {} tips would leave fewer than two",
            tip.len(),
            n
        )));
    }
    let mut phy = this.clone();
    if !this.is_rooted() {
        phy.root_edge = None;
    }
    phy.reorder(Order::Cladewise)?;
    let old_total = phy.n_nodes();
    let nedge = phy.edge.len();
    let e1: Vec<usize> = phy.edge.iter().map(|e| e[0] as usize).collect();
    let e2: Vec<usize> = phy.edge.iter().map(|e| e[1] as usize).collect();
    let mut keep = vec![true; nedge];
    // `keep[match(tip, edge2)] <- FALSE`
    for &t in &tip {
        if let Some(i) = e2.iter().position(|&c| c == t) {
            keep[i] = false;
        }
    }
    // trim.internal: drop internal edges without remaining descendants
    loop {
        let mut is_parent = vec![false; old_total];
        for i in 0..nedge {
            if keep[i] {
                is_parent[e1[i]] = true;
            }
        }
        let mut changed = false;
        for i in 0..nedge {
            if keep[i] && e2[i] >= n && !is_parent[e2[i]] {
                keep[i] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let mut edge: Vec<[usize; 2]> = Vec::new();
    let mut el: Vec<f64> = Vec::new();
    for i in 0..nedge {
        if keep[i] {
            edge.push([e1[i], e2[i]]);
            el.push(phy.edge_length[i]);
        }
    }
    // new terminal edges: child never a parent
    let mut is_parent = vec![false; old_total];
    for e in &edge {
        is_parent[e[0]] = true;
    }
    // rank() of the surviving old tip ids
    let mut surviving: Vec<usize> = edge
        .iter()
        .filter(|e| !is_parent[e[1]])
        .map(|e| e[1])
        .collect();
    surviving.sort_unstable();
    let new_n = surviving.len();
    let mut rank = vec![usize::MAX; old_total];
    for (r, &t) in surviving.iter().enumerate() {
        rank[t] = r;
    }
    let tip_label: Vec<String> = surviving
        .iter()
        .map(|&t| phy.tip_label[t].clone())
        .collect();
    // renumber
    let new_node = edge.len() + 1 - new_n;
    let old_root = n;
    let mut new_nb = vec![0usize; old_total];
    new_nb[old_root] = new_n;
    let mut internal_children: Vec<usize> = edge
        .iter()
        .filter(|e| is_parent[e[1]])
        .map(|e| e[1])
        .collect();
    internal_children.sort_unstable();
    for (k, &c) in internal_children.iter().enumerate() {
        new_nb[c] = new_n + 1 + k;
    }
    let mut node_label = None;
    if let Some(nl) = &phy.node_label {
        let mut out = Vec::new();
        for v in n..old_total {
            if new_nb[v] > 0 {
                out.push(nl[v - n].clone());
            }
        }
        node_label = Some(out);
    }
    let new_edge: Vec<[u32; 2]> = edge
        .iter()
        .map(|e| {
            let c = if is_parent[e[1]] {
                new_nb[e[1]]
            } else {
                rank[e[1]]
            };
            [new_nb[e[0]] as u32, c as u32]
        })
        .collect();
    let mut out = Tree {
        n_tips: new_n,
        n_node: new_node,
        edge: new_edge,
        edge_length: el,
        tip_label,
        node_label,
        root_edge: phy.root_edge,
        order: phy.order,
    };
    out.validate()?;
    collapse_singles_legacy(&mut out)?;
    Ok(out)
}

pub fn midpoint_legacy(tree: &Tree) -> Result<Tree> {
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
    let mut t = reroot_legacy(t, rn as usize)?;
    t.order = Order::Unspecified;
    t.reorder(Order::Cladewise)?;
    t.node_label = None;
    if let Some(old) = &tree.node_label {
        t.node_label = Some(support_labels_legacy(&t, tree, old));
    }
    Ok(t)
}

/// Port of `phangorn::reroot(tree, node, switch_root = TRUE)`.
fn reroot_legacy(mut tree: Tree, node: usize) -> Result<Tree> {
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
    collapse_singles_legacy(&mut tree)?;
    Ok(tree)
}

/// Tip-set key of a split: canonical (smaller) side as a bitset, ties by the
/// side containing tip 0.  Mirrors the unrooted split identity that
/// `SHORTwise` + `match` implement.
fn split_keys_legacy(t: &Tree) -> Vec<Vec<u64>> {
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
                if !n.is_multiple_of(64)
                    && let Some(l) = r.last_mut()
                {
                    *l &= (1u64 << (n % 64)) - 1;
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

fn popcount_legacy(s: &[u64]) -> usize {
    s.iter().map(|w| w.count_ones() as usize).sum()
}

/// `addConfidences.phylo(new, old)` with character labels: every internal
/// node of `new` gets the label of the first node of `old` that induces the
/// same unrooted split; trivial splits (one tip or all but one) and
/// unmatched splits get `NA`, rendered as the string `"NA"`.
pub fn support_labels_legacy(new: &Tree, old: &Tree, old_labels: &[String]) -> Vec<String> {
    let n = new.n_tips;
    let old_keys = split_keys_legacy(old);
    let mut first: HashMap<&[u64], usize> = HashMap::new();
    for (i, k) in old_keys.iter().enumerate() {
        first.entry(k.as_slice()).or_insert(i);
    }
    let new_keys = split_keys_legacy(new);
    (0..new.n_node)
        .map(|j| {
            let k = &new_keys[n + j];
            let l = popcount_legacy(k);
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
