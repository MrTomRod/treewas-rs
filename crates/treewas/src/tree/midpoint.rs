//! Port of `phangorn::midpoint.phylo` and the `ape::root` / `phangorn::reroot`
//! calls it makes (see [`super::Tree::midpoint`]).
//!
//! All node ids are 0-based here (R id minus one); the arithmetic mirrors the
//! R source line by line so that the resulting edge order and node numbering
//! are identical.

use std::collections::HashMap;

use super::{NO_PARENT, Order, Tree, reorder_rcpp};
use crate::error::{Error, Result};

/// Row of the edge leading into each node (`usize::MAX` for the root).  Rows
/// are unique per child in a valid tree, so this equals
/// `edge.iter().position(|e| e[1] == x)`.
fn rows_by_child(t: &Tree) -> Vec<usize> {
    let mut r = vec![usize::MAX; t.n_nodes()];
    for (i, e) in t.edge.iter().enumerate() {
        r[e[1] as usize] = i;
    }
    r
}

pub(super) fn first_max(v: &[f64]) -> usize {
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
    let row_of_child = rows_by_child(&t);
    let ind_row = row_of_child[ind];
    if ind_row == usize::MAX {
        return Err(Error::InvalidTree("tip without edge".into()));
    }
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
        .map(|&x| match row_of_child[x as usize] {
            usize::MAX => Err(Error::InvalidTree("broken path to root".into())),
            r => Ok(r),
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
pub(super) fn root_node(tree: &Tree, newroot: usize) -> Result<Tree> {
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
    let row_of_child = rows_by_child(&tree);
    let rows: Vec<usize> = path
        .iter()
        .map(|&x| match row_of_child[x as usize] {
            usize::MAX => Err(Error::InvalidTree("broken path to root".into())),
            r => Ok(r),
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

/// Preorder tip positions of `t` with the branch containing tip 0 visited
/// last at every node, so tip 0 gets position `n - 1`.  In this order the
/// tips below any node are a contiguous interval, and the side of the
/// corresponding unrooted split that does *not* contain tip 0 is one too
/// (a prefix `[0, lo)` when the node is an ancestor of tip 0).
fn tip_positions(t: &Tree) -> Vec<u32> {
    let n = t.n_tips;
    let parent = t.parents();
    let mut on_path = vec![false; t.n_nodes()];
    let mut v = 0u32;
    while v != NO_PARENT {
        on_path[v as usize] = true;
        v = parent[v as usize];
    }
    let ch = t.children();
    let mut pos = vec![0u32; n];
    let mut next = 0u32;
    let mut stack = vec![t.root()];
    while let Some(v) = stack.pop() {
        if (v as usize) < n {
            pos[v as usize] = next;
            next += 1;
            continue;
        }
        // pushed so that the path child is popped last
        for &c in ch[v as usize].iter().filter(|&&c| on_path[c as usize]) {
            stack.push(c);
        }
        for &c in ch[v as usize]
            .iter()
            .rev()
            .filter(|&&c| !on_path[c as usize])
        {
            stack.push(c);
        }
    }
    pos
}

/// Exact identity of the unrooted split induced by every node: the side not
/// containing tip 0 as an interval `(lo, hi)` of `pos`-positions (`(MAX, -1)`
/// for the empty side), or `None` if that side is not an interval in this
/// order, together with the size of the smaller side.  Two nodes (of trees
/// over the same tips and the same `pos`) induce the same split iff their
/// intervals are equal, because an interval is determined by its endpoints.
/// `O(N)` time and memory.
fn split_intervals(t: &Tree, pos: &[u32]) -> Vec<(Option<(i64, i64)>, usize)> {
    let n = t.n_tips;
    let total = t.n_nodes();
    let ch = t.children();
    let post: Vec<u32> = t.postorder().collect();
    let mut smin = vec![i64::MAX; total];
    let mut smax = vec![-1i64; total];
    let mut cnt = vec![0usize; total];
    for i in 0..n {
        smin[i] = pos[i] as i64;
        smax[i] = pos[i] as i64;
        cnt[i] = 1;
    }
    for &v in &post {
        let v = v as usize;
        for &c in &ch[v] {
            let c = c as usize;
            smin[v] = smin[v].min(smin[c]);
            smax[v] = smax[v].max(smax[c]);
            cnt[v] += cnt[c];
        }
    }
    // min / max position among tips *outside* each subtree
    let mut omin = vec![i64::MAX; total];
    let mut omax = vec![-1i64; total];
    for &p in post.iter().rev() {
        let p = p as usize;
        let (mut m1, mut m2) = (i64::MAX, i64::MAX);
        let (mut x1, mut x2) = (-1i64, -1i64);
        for &c in &ch[p] {
            let c = c as usize;
            if smin[c] < m1 {
                m2 = m1;
                m1 = smin[c];
            } else if smin[c] < m2 {
                m2 = smin[c];
            }
            if smax[c] > x1 {
                x2 = x1;
                x1 = smax[c];
            } else if smax[c] > x2 {
                x2 = smax[c];
            }
        }
        for &c in &ch[p] {
            let c = c as usize;
            // positions are distinct, so equality identifies the child itself
            let sib_min = if smin[c] == m1 { m2 } else { m1 };
            let sib_max = if smax[c] == x1 { x2 } else { x1 };
            omin[c] = omin[p].min(sib_min);
            omax[c] = omax[p].max(sib_max);
        }
    }
    let last = n as i64 - 1;
    (0..total)
        .map(|v| {
            let (lo, hi, c) = if smax[v] == last {
                (omin[v], omax[v], n - cnt[v])
            } else {
                (smin[v], smax[v], cnt[v])
            };
            let key = if c == 0 {
                Some((i64::MAX, -1))
            } else if hi - lo + 1 == c as i64 {
                Some((lo, hi))
            } else {
                None
            };
            (key, c.min(n - c))
        })
        .collect()
}

/// `addConfidences.phylo(new, old)` with character labels: every internal
/// node of `new` gets the label of the first node of `old` that induces the
/// same unrooted split; trivial splits (one tip or all but one) and
/// unmatched splits get `NA`, rendered as the string `"NA"`.
///
/// Exact and `O(N)` (see [`split_intervals`]); the earlier dense-bitset
/// formulation is kept in the tests as the reference.
pub(super) fn support_labels(new: &Tree, old: &Tree, old_labels: &[String]) -> Vec<String> {
    let n = new.n_tips;
    let pos = tip_positions(old);
    let old_keys = split_intervals(old, &pos);
    let mut first: HashMap<(i64, i64), usize> = HashMap::new();
    for (i, (k, _)) in old_keys.iter().enumerate().skip(old.n_tips) {
        if let Some(k) = k {
            first.entry(*k).or_insert(i);
        }
    }
    let new_keys = split_intervals(new, &pos);
    (0..new.n_node)
        .map(|j| {
            let (k, l) = &new_keys[n + j];
            if *l == 1 || l + 1 == n || *l == n {
                return "NA".to_string();
            }
            match k.and_then(|k| first.get(&k)) {
                Some(&i) => old_labels[i - old.n_tips].clone(),
                None => "NA".to_string(),
            }
        })
        .collect()
}
