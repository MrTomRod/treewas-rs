//! Compiled "down-pass programs" shared by the Fitch score and the ACCTRAN
//! reconstruction.
//!
//! phangorn's C++ `Fitch` class (`src/fitch64.cpp`) works on a tree in
//! *postorder* edge order and processes the edge matrix **two rows at a
//! time**: rows `k, k+1` are assumed to be the two child edges of the same
//! parent (`traverse`, `sitewise_pscore`), and a final unpaired row (odd
//! number of edges: ape's "unrooted binary" tree whose root has three
//! children) is merged into its parent with `update_vector_single`.  For
//! binary trees this is exactly the Fitch algorithm.  For trees with a
//! multifurcation the pairing silently mixes up edges of different parents
//! (`phangorn::pace` does not call `multi2di`, unlike `phangorn::fitch`).
//!
//! A [`Program`] is the list of set operations of such a down pass.  It is
//! built either *literally* from the edge matrix (R behaviour, also used for
//! all valid binary trees) or node-wise with the exact n-ary Fitch–Hartigan
//! rule ([`Program::exact`]) which is the correct generalisation to
//! multifurcations.

use crate::error::{Error, Result};
use crate::tree::{Order, Tree};

/// One set operation of the down pass (state sets are bit masks / flags).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Op {
    /// `dst = fitch_join(a, b)`; costs one substitution if `a ∩ b = ∅`.
    Pair { dst: u32, a: u32, b: u32 },
    /// `dst = fitch_join(dst, c)` (phangorn `update_vector_single`).
    Single { dst: u32, c: u32 },
    /// n-ary Fitch–Hartigan: `dst` = states supported by the maximal number
    /// of the `len` children `kids[start..start+len]`; costs `len − max`.
    Vote { dst: u32, start: u32, len: u32 },
}

/// A compiled down pass plus the top-down edge list of the ACCTRAN pass.
#[derive(Clone, Debug)]
pub(crate) struct Program {
    pub n_tips: usize,
    /// Number of node slots (real nodes plus scratch nodes of resolved
    /// polytomies).  Slots `0..n_tips` are tips.
    pub n_slots: usize,
    /// Number of real nodes (`n_tips + n_node`).
    pub n_nodes: usize,
    pub ops: Vec<Op>,
    pub kids: Vec<u32>,
    /// `(parent, child)` for every edge into an *internal* child, parents
    /// before children (reverse postorder).
    pub topdown: Vec<[u32; 2]>,
}

/// `reorder(reorder(tree, "pruningwise"), "postorder")`: the edge order seen
/// by `phangorn:::ptree` when called from treeWAS' `get.ancestral.pars`.
pub(crate) fn pruningwise_then_postorder(tree: &Tree) -> Result<Tree> {
    let mut t = tree.clone();
    t.reorder(Order::Pruningwise)?;
    t.reorder(Order::Postorder)?;
    Ok(t)
}

/// `ape::is.binary(tree)` (a root with three children counts as binary if
/// the tree is unrooted, i.e. has no `root.edge`).
pub(crate) fn is_binary_ape(tree: &Tree) -> bool {
    let deg = tree.out_degree();
    let root = tree.n_tips;
    let rooted = tree.is_rooted();
    deg.iter().enumerate().skip(tree.n_tips).all(|(i, &d)| {
        if i == root {
            if rooted { d == 2 } else { d == 3 }
        } else {
            d == 2
        }
    })
}

impl Program {
    fn from_edges_postorder(tree: &Tree) -> Program {
        let n_tips = tree.n_tips;
        let n_nodes = tree.n_nodes();
        let ne = tree.edge.len();
        let nl = ne - ne % 2;
        let mut ops = Vec::with_capacity(ne / 2 + 1);
        let mut k = 0;
        while k < nl {
            ops.push(Op::Pair {
                dst: tree.edge[k][0],
                a: tree.edge[k][1],
                b: tree.edge[k + 1][1],
            });
            k += 2;
        }
        if ne % 2 == 1 {
            ops.push(Op::Single {
                dst: tree.edge[nl][0],
                c: tree.edge[nl][1],
            });
        }
        Program {
            n_tips,
            n_slots: n_nodes,
            n_nodes,
            ops,
            kids: Vec::new(),
            topdown: topdown(tree),
        }
    }

    /// Literal port of phangorn's edge-pair traversal.  `tree` must be in
    /// postorder.  Valid for binary trees; garbage-in/garbage-out (exactly as
    /// R) for multifurcations.
    pub(crate) fn literal(tree: &Tree) -> Program {
        Self::from_edges_postorder(tree)
    }

    /// Node-wise exact program: binary nodes use `Pair`, nodes with more (or
    /// fewer) children use the n-ary Fitch–Hartigan `Vote`.  Valid binary
    /// trees (including ape's trifurcating-root convention) are compiled
    /// literally, so results agree with R there.  `tree` must be in
    /// postorder.
    pub(crate) fn exact(tree: &Tree) -> Program {
        if is_binary_ape(tree) {
            return Self::from_edges_postorder(tree);
        }
        let n_tips = tree.n_tips;
        let n_nodes = tree.n_nodes();
        let ch = tree.children();
        let mut ops = Vec::new();
        let mut kids = Vec::new();
        for v in tree.postorder() {
            let v = v as usize;
            if v < n_tips {
                continue;
            }
            let c = &ch[v];
            if c.len() == 2 {
                ops.push(Op::Pair {
                    dst: v as u32,
                    a: c[0],
                    b: c[1],
                });
            } else {
                let start = kids.len() as u32;
                kids.extend_from_slice(c);
                ops.push(Op::Vote {
                    dst: v as u32,
                    start,
                    len: c.len() as u32,
                });
            }
        }
        Program {
            n_tips,
            n_slots: n_nodes,
            n_nodes,
            ops,
            kids,
            topdown: topdown(tree),
        }
    }

    /// Program for the tree `phangorn::fitch` actually scores when R's
    /// `multi2di(tree)` (random resolution) has been applied: every
    /// polytomy with three children is resolved as
    /// `((d[t1], d[t2]), d[t3])` with `t = sample(3)`, consuming exactly the
    /// random numbers R consumes (`sample(N)`, then `rtopology`→`rtree(3)`:
    /// `sample(3)` + `runif(4)`).  Polytomies with four or more children
    /// need `ape::rtopology`/`root.phylo` and are not supported
    /// (returns an error).
    pub(crate) fn resolved_random(tree: &Tree, rng: &mut crate::rng::RRng) -> Result<Program> {
        if is_binary_ape(tree) {
            return Ok(Self::from_edges_postorder(tree));
        }
        let n_tips = tree.n_tips;
        let n_nodes = tree.n_nodes();
        let deg = tree.out_degree();
        let ch = tree.children(); // children in postorder-edge row order
        // multi2di loops over `which(degree > 2)` in ascending node id,
        // degree counted as in tabulate(edge[, 1]) (children only).
        let mut resolved: Vec<Option<[u32; 3]>> = vec![None; n_nodes];
        for v in n_tips..n_nodes {
            let d = deg[v] as usize;
            if d > 2 {
                if d > 3 {
                    return Err(Error::InvalidArgument(format!(
                        "polytomy with {d} children: the random multi2di of phangorn::fitch is only \
                         reproduced for 3 children; use Polytomies::Exact"
                    )));
                }
                let t = rng.sample_int(3, 3)?; // sample(length(desc))
                let _ = rng.sample_int(3, 3)?; // rtree(3): sample(tip.label)
                let _ = rng.runif(4); // rtree(3): br = runif(nbr)
                resolved[v] = Some([ch[v][t[0]], ch[v][t[1]], ch[v][t[2]]]);
            }
        }
        let mut next_scratch = n_nodes as u32;
        let mut ops = Vec::new();
        for v in tree.postorder() {
            let v = v as usize;
            if v < n_tips {
                continue;
            }
            if let Some(d) = resolved[v] {
                let s = next_scratch;
                next_scratch += 1;
                ops.push(Op::Pair {
                    dst: s,
                    a: d[0],
                    b: d[1],
                });
                ops.push(Op::Pair {
                    dst: v as u32,
                    a: s,
                    b: d[2],
                });
            } else {
                let c = &ch[v];
                match c.len() {
                    2 => ops.push(Op::Pair {
                        dst: v as u32,
                        a: c[0],
                        b: c[1],
                    }),
                    1 => ops.push(Op::Single {
                        dst: v as u32,
                        c: c[0],
                    }),
                    n => {
                        return Err(Error::InvalidTree(format!(
                            "internal node {v} has {n} children"
                        )));
                    }
                }
            }
        }
        // A root with three children inside an otherwise non-binary tree has
        // been resolved above (degree > 2), so only binary nodes remain.
        Ok(Program {
            n_tips,
            n_slots: next_scratch as usize,
            n_nodes,
            ops,
            kids: Vec::new(),
            topdown: topdown(tree),
        })
    }
}

fn topdown(tree: &Tree) -> Vec<[u32; 2]> {
    tree.edge
        .iter()
        .rev()
        .filter(|e| e[1] as usize >= tree.n_tips)
        .copied()
        .collect()
}

impl Program {
    /// Execute the down pass on bit-mask state sets (`sets.len() >= n_slots`,
    /// tips already filled, internal slots arbitrary).  Returns the Fitch
    /// parsimony score.  Internal node sets are reset first, so nodes that a
    /// (garbage) literal program never writes stay empty, as phangorn's
    /// zero-initialised vectors do.
    #[inline]
    pub(crate) fn run_down(&self, sets: &mut [u8]) -> u32 {
        sets[self.n_tips..self.n_slots].fill(0);
        let mut cost = 0u32;
        for op in &self.ops {
            match *op {
                Op::Pair { dst, a, b } => {
                    let (x, y) = (sets[a as usize], sets[b as usize]);
                    let i = x & y;
                    if i != 0 {
                        sets[dst as usize] = i;
                    } else {
                        sets[dst as usize] = x | y;
                        cost += 1;
                    }
                }
                Op::Single { dst, c } => {
                    let (x, y) = (sets[dst as usize], sets[c as usize]);
                    let i = x & y;
                    if i != 0 {
                        sets[dst as usize] = i;
                    } else {
                        sets[dst as usize] = x | y;
                        cost += 1;
                    }
                }
                Op::Vote { dst, start, len } => {
                    let mut cnt = [0u32; 8];
                    for &c in &self.kids[start as usize..(start + len) as usize] {
                        let s = sets[c as usize];
                        for (b, ct) in cnt.iter_mut().enumerate() {
                            *ct += ((s >> b) & 1) as u32;
                        }
                    }
                    let m = *cnt.iter().max().unwrap();
                    let mut set = 0u8;
                    if m > 0 {
                        for (b, &ct) in cnt.iter().enumerate() {
                            if ct == m {
                                set |= 1 << b;
                            }
                        }
                    }
                    sets[dst as usize] = set;
                    cost += len - m;
                }
            }
        }
        cost
    }

    /// ACCTRAN second pass (`Fitch::acctran_traverse`): going down the tree
    /// each internal child set is replaced by its intersection with the
    /// (already final) parent set if that is non-empty.
    #[inline]
    pub(crate) fn run_acctran(&self, sets: &mut [u8]) {
        for &[p, c] in &self.topdown {
            let i = sets[c as usize] & sets[p as usize];
            if i != 0 {
                sets[c as usize] = i;
            }
        }
    }
}
