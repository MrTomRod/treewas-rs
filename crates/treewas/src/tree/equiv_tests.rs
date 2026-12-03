//! Equivalence of the linear-time tree algorithms with the v1.1.0 ones kept
//! in `legacy.rs`, on thousands of random trees with fixed seeds.

use super::legacy::*;
use super::midpoint::{midpoint, root_node, support_labels};
use super::{NO_PARENT, Order, Tree, neworder_pruningwise, neworder_pruningwise_literal};
use std::sync::atomic::Ordering::Relaxed;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p && p > 0.0
    }
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i + 1);
            v.swap(i, j);
        }
    }
}

#[derive(Clone, Copy)]
struct Shape {
    /// caterpillar-like joins instead of random joins
    cat: f64,
    /// probability that an internal edge is contracted (polytomies)
    contract: f64,
    /// probability that an edge gets a singleton node on it
    single: f64,
    /// shuffle row order / ids (non-ape numbering)
    scramble: bool,
    /// node labels: 0 none, otherwise number of distinct values
    labels: usize,
    /// lengths: allow zero / negative values
    odd_lengths: bool,
    /// root must have >= 3 children
    unrooted: bool,
}

fn random_shape(r: &mut Rng, unrooted: bool) -> Shape {
    Shape {
        cat: [0.0, 0.0, 0.5, 1.0][r.below(4)],
        contract: [0.0, 0.1, 0.4, 0.8][r.below(4)],
        single: [0.0, 0.0, 0.0, 0.2][r.below(4)],
        scramble: r.chance(0.5),
        labels: [0, 0, 1, 3, 1000][r.below(5)],
        odd_lengths: r.chance(0.3),
        unrooted,
    }
}

/// Random tree over `n` tips (children lists, node ids tips `0..n`, internal
/// `n..`), converted to an arbitrary valid [`Tree`].
fn gen_tree(r: &mut Rng, n: usize, sh: Shape) -> Tree {
    // abstract nodes: tips 0..n, internal created later (ids n..)
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut pool: Vec<usize> = (0..n).collect();
    r.shuffle(&mut pool);
    let mut last: Option<usize> = None;
    while pool.len() > 1 {
        let (a, b) = if let (Some(l), true) = (last, r.chance(sh.cat)) {
            let pos = pool.iter().position(|&x| x == l).unwrap();
            pool.swap_remove(pos);
            let b = pool.swap_remove(r.below(pool.len()));
            (l, b)
        } else {
            let a = pool.swap_remove(r.below(pool.len()));
            let b = pool.swap_remove(r.below(pool.len()));
            (a, b)
        };
        let id = children.len();
        children.push(vec![a, b]);
        pool.push(id);
        last = Some(id);
    }
    let mut root = pool[0];
    // contract internal edges (never the root)
    let mut parent = vec![usize::MAX; children.len()];
    for (p, ch) in children.iter().enumerate() {
        for &c in ch {
            parent[c] = p;
        }
    }
    let mut dead = vec![false; children.len()];
    // process from the top (ids grow towards the root, so go downwards)
    for v in (n..children.len()).rev() {
        if v == root || !r.chance(sh.contract) {
            continue;
        }
        let p = parent[v];
        dead[v] = true;
        let kids = std::mem::take(&mut children[v]);
        for &k in &kids {
            parent[k] = p;
        }
        let pos = children[p].iter().position(|&x| x == v).unwrap();
        children[p].splice(pos..=pos, kids);
    }
    if sh.unrooted && children[root].len() < 3 {
        // make the root a trifurcation by contracting a child of the root
        if let Some(pos) = children[root].iter().position(|&c| c >= n) {
            let v = children[root][pos];
            dead[v] = true;
            let kids = std::mem::take(&mut children[v]);
            children[root].splice(pos..=pos, kids);
        }
    }
    // singletons on edges
    let mut edges: Vec<(usize, usize)> = Vec::new(); // (parent, child)
    let mut stack = vec![root];
    let mut next_id = children.len();
    let mut kids_of: std::collections::HashMap<usize, Vec<usize>> = Default::default();
    while let Some(v) = stack.pop() {
        let mut ks = Vec::new();
        for &c in &children[v] {
            let mut c2 = c;
            if r.chance(sh.single) {
                let s = next_id;
                next_id += 1;
                kids_of.insert(s, vec![c]);
                c2 = s;
            }
            ks.push(c2);
            stack.push(c);
        }
        kids_of.insert(v, ks);
    }
    if r.chance(sh.single) && !sh.unrooted {
        let s = next_id;
        kids_of.insert(s, vec![root]);
        root = s;
    }
    // collect nodes reachable from root, preorder (children in given order)
    let mut order = Vec::new();
    let mut st = vec![root];
    while let Some(v) = st.pop() {
        order.push(v);
        if let Some(ks) = kids_of.get(&v) {
            for &c in ks.iter().rev() {
                st.push(c);
                edges.push((v, c));
            }
        }
    }
    // ids: tips keep 0..n (possibly permuted), root = n, others random
    let internals: Vec<usize> = order.iter().copied().filter(|&v| v >= n).collect();
    let mut ids: Vec<usize> = (n + 1..n + internals.len()).collect();
    if sh.scramble {
        r.shuffle(&mut ids);
    }
    let mut map = std::collections::HashMap::new();
    let mut it = ids.into_iter();
    for &v in &internals {
        if v == root {
            map.insert(v, n);
        } else {
            map.insert(v, it.next().unwrap());
        }
    }
    let mut tip_perm: Vec<usize> = (0..n).collect();
    if sh.scramble {
        r.shuffle(&mut tip_perm);
    }
    for (t, &p) in tip_perm.iter().enumerate() {
        map.insert(t, p);
    }
    // edges in preorder of the (re-ordered) traversal = cladewise-like
    let mut rows: Vec<[u32; 2]> = Vec::new();
    // `edges` was pushed in reverse sibling order; rebuild in preorder
    let mut st = vec![root];
    while let Some(v) = st.pop() {
        if let Some(ks) = kids_of.get(&v) {
            for &c in ks {
                rows.push([map[&v] as u32, map[&c] as u32]);
            }
            for &c in ks.iter().rev() {
                st.push(c);
            }
        }
    }
    // the loop above emits sibling rows together (parent-grouped), which is a
    // valid but non-cladewise order; optionally scramble further
    if sh.scramble {
        r.shuffle(&mut rows);
    }
    let el: Vec<f64> = (0..rows.len())
        .map(|_| {
            if sh.odd_lengths {
                match r.below(6) {
                    0 => 0.0,
                    1 => -((r.below(5) + 1) as f64) * 0.25,
                    _ => (r.below(40) + 1) as f64 * 0.125,
                }
            } else {
                (r.below(1000) + 1) as f64 / 64.0
            }
        })
        .collect();
    let n_node = rows.len() + 1 - n;
    let node_label = if sh.labels == 0 {
        None
    } else {
        Some(
            (0..n_node)
                .map(|_| {
                    let k = r.below(sh.labels);
                    if k == 0 && sh.labels > 1 {
                        String::new()
                    } else {
                        format!("{}", 50 + k)
                    }
                })
                .collect(),
        )
    };
    let tip_label: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
    let root_edge = if sh.unrooted || !r.chance(0.3) {
        None
    } else {
        Some(0.5)
    };
    let t = Tree::new(
        n,
        rows,
        el,
        tip_label,
        node_label,
        root_edge,
        Order::Unspecified,
    )
    .unwrap_or_else(|e| panic!("generator produced invalid tree: {e}"));
    assert_nice(&t);
    t
}

fn assert_nice(t: &Tree) {
    let deg = t.out_degree();
    for (v, &d) in deg.iter().enumerate().skip(t.n_tips) {
        assert!(d > 0, "childless internal node {v}: {t:?}");
    }
}

fn n_for(r: &mut Rng, i: usize) -> usize {
    match i % 10 {
        0 => 3 + r.below(3),
        1..=6 => 3 + r.below(12),
        7 | 8 => 10 + r.below(60),
        _ => 50 + r.below(250),
    }
}

/// Literal result, or `None` if the C-port itself panics (a quirk of the
/// original on some degenerate trees, e.g. singleton nodes).
fn literal(t: &Tree) -> Option<Vec<usize>> {
    std::panic::catch_unwind(|| neworder_pruningwise_literal(&t.edge, t.n_tips, t.n_node)).ok()
}

fn fast(t: &Tree) -> Option<Vec<usize>> {
    std::panic::catch_unwind(|| neworder_pruningwise(&t.edge, t.n_tips, t.n_node)).ok()
}

fn same(a: &Tree, b: &Tree) -> bool {
    a.n_tips == b.n_tips
        && a.n_node == b.n_node
        && a.edge == b.edge
        && a.edge_length.len() == b.edge_length.len()
        && a.edge_length
            .iter()
            .zip(&b.edge_length)
            .all(|(x, y)| x.to_bits() == y.to_bits())
        && a.tip_label == b.tip_label
        && a.node_label == b.node_label
        && a.root_edge.map(f64::to_bits) == b.root_edge.map(f64::to_bits)
        && a.order == b.order
}

fn same_res(a: &crate::error::Result<Tree>, b: &crate::error::Result<Tree>) -> bool {
    match (a, b) {
        (Ok(x), Ok(y)) => same(x, y),
        (Err(x), Err(y)) => x.to_string() == y.to_string(),
        _ => false,
    }
}

#[test]
fn pruningwise_matches_literal() {
    let mut r = Rng(1);
    let before = super::PRUNINGWISE_FALLBACKS.load(Relaxed);
    let cases = 6000;
    let mut lit_panics = 0;
    let mut lit_panics_free = 0;
    let mut free_fb = 0;
    for i in 0..cases {
        let n = n_for(&mut r, i);
        let sh = random_shape(&mut r, false);
        let mut t = gen_tree(&mut r, n, Shape { single: 0.0, ..sh });
        if t.n_node < 2 {
            continue;
        }
        t.reorder(Order::Cladewise).unwrap();
        let f0 = super::PRUNINGWISE_FALLBACKS.load(Relaxed);
        let a = fast(&t);
        free_fb += super::PRUNINGWISE_FALLBACKS.load(Relaxed) - f0;
        let b = literal(&t);
        if b.is_none() {
            eprintln!(
                "LITPANIC scramble={} n_tips={} edge={:?}",
                sh.scramble, t.n_tips, t.edge
            );
            lit_panics_free += 1;
        }
        assert_eq!(a, b, "case {i}");
        // singleton-bearing trees too
        let mut t = gen_tree(&mut r, n, Shape { single: 0.2, ..sh });
        if t.n_node < 2 {
            continue;
        }
        t.reorder(Order::Cladewise).unwrap();
        let a = fast(&t);
        let b = literal(&t);
        if b.is_none() {
            lit_panics += 1;
        }
        assert_eq!(a, b, "singleton case {i}");
    }
    let fb = super::PRUNINGWISE_FALLBACKS.load(Relaxed) - before;
    eprintln!(
        "pruningwise fallbacks: {fb} of {}; literal panics: {lit_panics_free} (singleton-free), {lit_panics} (singletons)",
        2 * cases
    );
    eprintln!("fallbacks on singleton-free trees: {free_fb} of {cases}");
    // the fast path must be the one actually exercised
    assert!(
        free_fb * 50 < cases,
        "too many literal fallbacks: {free_fb}"
    );
}

#[test]
fn pruningwise_caterpillars_and_combs() {
    for n in [3usize, 4, 5, 17, 200, 1000] {
        for rooted in [false, true] {
            let mut r = Rng(n as u64);
            for cat in [1.0, 0.9] {
                let sh = Shape {
                    cat,
                    contract: 0.0,
                    single: 0.0,
                    scramble: false,
                    labels: 0,
                    odd_lengths: false,
                    unrooted: !rooted,
                };
                let mut t = gen_tree(&mut r, n, sh);
                t.reorder(Order::Cladewise).unwrap();
                if t.n_node < 2 {
                    continue;
                }
                assert_eq!(
                    neworder_pruningwise(&t.edge, t.n_tips, t.n_node),
                    neworder_pruningwise_literal(&t.edge, t.n_tips, t.n_node)
                );
            }
        }
    }
}

#[test]
fn collapse_singles_matches_legacy() {
    let mut r = Rng(2);
    for i in 0..6000 {
        let n = n_for(&mut r, i);
        let sh = random_shape(&mut r, false);
        let sh = Shape {
            single: [0.0, 0.2, 0.6][r.below(3)],
            ..sh
        };
        let t = gen_tree(&mut r, n, sh);
        let (mut a, mut b) = (t.clone(), t.clone());
        let ra = a.collapse_singles().map(|_| a.clone());
        let rb = collapse_singles_legacy(&mut b).map(|_| b.clone());
        assert!(same_res(&ra, &rb), "case {i}: {ra:?} vs {rb:?}");
    }
}

#[test]
fn drop_tips_matches_legacy() {
    let mut r = Rng(3);
    for i in 0..6000 {
        let n = n_for(&mut r, i);
        let sh = random_shape(&mut r, false);
        let t = gen_tree(&mut r, n, sh);
        let rate = [0.02, 0.1, 0.5, 0.9, 0.99][r.below(5)];
        let mut labels: Vec<String> = (0..n)
            .filter(|_| r.chance(rate))
            .map(|k| format!("t{k}"))
            .collect();
        if r.chance(0.2) {
            labels.push("not-a-tip".into());
        }
        if r.chance(0.1) && !labels.is_empty() {
            labels.push(labels[0].clone());
        }
        // sometimes drop a whole clade
        if r.chance(0.3) {
            let ch = t.children();
            let v = (n + r.below(t.n_node)) as u32;
            let mut st = vec![v];
            while let Some(x) = st.pop() {
                if (x as usize) < n {
                    labels.push(t.tip_label[x as usize].clone());
                } else {
                    st.extend(ch[x as usize].iter().copied());
                }
            }
        }
        let a = t.drop_tips(&labels);
        let b = drop_tips_legacy(&t, &labels);
        assert!(same_res(&a, &b), "case {i}: {a:?} vs {b:?}");
    }
}

#[test]
fn midpoint_matches_legacy() {
    let mut r = Rng(4);
    let mut ok = 0;
    for i in 0..6000 {
        let n = n_for(&mut r, i);
        let sh = random_shape(&mut r, true);
        let sh = Shape { single: 0.0, ..sh };
        let t = gen_tree(&mut r, n, sh);
        let a = midpoint(&t);
        let b = midpoint_legacy(&t);
        assert!(same_res(&a, &b), "case {i}: {a:?} vs {b:?}");
        ok += a.is_ok() as usize;
    }
    assert!(ok > 4000, "only {ok} successful midpoints");
}

#[test]
fn midpoint_of_prepared_trees_matches_legacy() {
    // trees that went through reorder(pruningwise) first, as in the pipeline
    let mut r = Rng(5);
    for i in 0..3000 {
        let n = n_for(&mut r, i);
        let sh = random_shape(&mut r, true);
        let mut t = gen_tree(&mut r, n, Shape { single: 0.0, ..sh });
        if t.n_node < 2 {
            continue;
        }
        t.reorder(Order::Pruningwise).unwrap();
        assert!(same_res(&midpoint(&t), &midpoint_legacy(&t)), "case {i}");
    }
}

#[test]
fn support_labels_matches_bitset_reference() {
    let mut r = Rng(6);
    let mut matched = 0usize;
    for i in 0..8000 {
        let n = if i % 2 == 0 {
            3 + r.below(8)
        } else {
            n_for(&mut r, i)
        };
        let sh = random_shape(&mut r, false);
        let sh = Shape {
            labels: [3usize, 1000, 1][r.below(3)],
            ..sh
        };
        let old = gen_tree(&mut r, n, sh);
        let labels = old.node_label.clone().unwrap();
        // several "new" trees: re-rootings (all splits shared), the midpoint
        // tree, and unrelated random trees (few shared splits)
        let mut news: Vec<Tree> = Vec::new();
        if old.out_degree()[n] >= 3 {
            for _ in 0..2 {
                let target = n + r.below(old.n_node);
                if let Ok(t) = root_node(&old, target) {
                    news.push(t);
                }
            }
        }
        let shn = random_shape(&mut r, false);
        news.push(gen_tree(&mut r, n, shn));
        if let Ok(m) = midpoint_legacy(&old) {
            news.push(m);
        }
        for nw in &news {
            let a = support_labels(nw, &old, &labels);
            let b = support_labels_legacy(nw, &old, &labels);
            assert_eq!(a, b, "case {i}");
            matched += a.iter().filter(|s| *s != "NA").count();
        }
    }
    assert!(matched > 10_000, "matched {matched}: test is too weak");
}

#[test]
fn deep_tree_support_labels_is_linear_and_correct() {
    // 20,000-tip unrooted caterpillar with labels: the legacy bitset version
    // would need (2n/64)*2n words; just check against the cheap invariant
    // that a midpoint re-rooting keeps every non-trivial split's label.
    let n = 20_000;
    let mut r = Rng(7);
    let sh = Shape {
        cat: 1.0,
        contract: 0.0,
        single: 0.0,
        scramble: false,
        labels: 1000,
        odd_lengths: false,
        unrooted: true,
    };
    let t = gen_tree(&mut r, n, sh);
    let m = midpoint(&t).unwrap();
    assert_eq!(m.n_tips, n);
    let ml = m.node_label.as_ref().unwrap();
    let tl = t.node_label.as_ref().unwrap();
    // Re-rooting keeps every split, so every internal node of `m` carries a
    // label of `t` (none is "NA"), and at most the label of the one edge that
    // got the new root on it is missing from `m`.
    assert!(ml.iter().all(|l| l != "NA"));
    let mut count = std::collections::HashMap::<&str, i64>::new();
    for l in tl {
        *count.entry(l.as_str()).or_default() += 1;
    }
    for l in ml {
        *count.entry(l.as_str()).or_default() -= 1;
    }
    let missing: i64 = count.values().filter(|&&c| c > 0).sum();
    let extra: i64 = count.values().filter(|&&c| c < 0).map(|c| -c).sum();
    assert!(missing <= 1, "{missing} labels of the input were lost");
    assert!(extra <= 2, "{extra} labels appeared out of nowhere");
    let _ = NO_PARENT;
}
