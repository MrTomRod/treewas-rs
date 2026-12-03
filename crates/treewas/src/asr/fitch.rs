//! Fitch parsimony scores: port of treeWAS' `get.fitch.n.mts`
//! (`phangorn::fitch(tree, phyDat, site = "site")`).
//!
//! * Characters are scored with levels `c(0, 1)` and `ambiguity = NA`: a
//!   missing genotype is the wildcard set `{0, 1}` and never costs anything.
//! * `phangorn::fitch` first calls `multi2di(tree)` when `!is.binary(tree)`.
//!   `multi2di` resolves polytomies **randomly** (`random = TRUE`), so on a
//!   multifurcating tree the scores depend on the R RNG state: this is an R
//!   quirk (documented in `validation/FIXTURES.md`, S5).
//!
//! # Handling of the random `multi2di` (policy)
//!
//! * [`Polytomies::Exact`] (**default**): the polytomies are scored as they
//!   are, with the exact n-ary Fitch–Hartigan rule (the true parsimony score
//!   of the multifurcating tree).  Deterministic, independent of any RNG, and
//!   identical to R on binary trees.  This *fixes* the R behaviour.
//! * [`Polytomies::RRandom`]: strict-R replication.  The resolution of every
//!   polytomy with exactly three children is reproduced bit-exactly from the
//!   supplied RNG (see [`Program::resolved_random`](super::program)).
//!   Polytomies with four or more children would need `ape::rtopology` and
//!   return an error.
//!
//! The trifurcating root of an *unrooted* binary tree (ape's convention:
//! `is.binary` is `TRUE`) is processed as phangorn does, in both modes.

use rayon::prelude::*;

use super::program::Program;
use crate::data::SnpMatrix;
use crate::error::{Error, Result};
use crate::rng::RRng;
use crate::tree::{Order, Tree};

/// How polytomies are treated by [`FitchKernel`] / [`fitch_n_subs`].
pub enum Polytomies<'a> {
    /// Exact n-ary Fitch–Hartigan score of the tree as given (default,
    /// fixes R's RNG dependence).
    Exact,
    /// Replicate R's `multi2di(tree)` (random resolution) using this RNG
    /// stream.  Only polytomies of three children are supported.
    RRandom(&'a mut RRng),
}

/// Allocation-free per-locus Fitch scorer for a fixed tree.
///
/// `tips` arguments are genotype codes (`0`, `1`, `NA = 2`) **in tree tip
/// id order** (use [`super::tip_row_order`] to align matrix rows).
#[derive(Clone, Debug)]
pub struct FitchKernel {
    prog: Program,
}

/// Scratch space of a [`FitchKernel`]; reuse it across loci (one per thread).
#[derive(Clone, Debug)]
pub struct FitchWorkspace {
    sets: Vec<u8>,
}

impl FitchKernel {
    /// Compile the down pass for `tree` (`reorder(tree, "postorder")` is
    /// applied internally, as `phangorn::fitch` does).
    pub fn new(tree: &Tree, polytomies: Polytomies<'_>) -> Result<FitchKernel> {
        let mut t = tree.clone();
        t.reorder(Order::Postorder)?;
        let prog = match polytomies {
            Polytomies::Exact => Program::exact(&t),
            Polytomies::RRandom(rng) => Program::resolved_random(&t, rng)?,
        };
        Ok(FitchKernel { prog })
    }

    /// Number of tips the kernel expects.
    pub fn n_tips(&self) -> usize {
        self.prog.n_tips
    }

    /// A fresh workspace.
    pub fn workspace(&self) -> FitchWorkspace {
        FitchWorkspace {
            sets: vec![0; self.prog.n_slots],
        }
    }

    /// Parsimony score (minimum number of substitutions) of one locus.
    #[inline]
    pub fn score(&self, tips: &[u8], ws: &mut FitchWorkspace) -> u32 {
        debug_assert_eq!(tips.len(), self.prog.n_tips);
        for (s, &g) in ws.sets.iter_mut().zip(tips) {
            // 0 -> {0}, 1 -> {1}, NA (ambiguity) -> {0, 1}
            *s = match g {
                0 => 1,
                1 => 2,
                _ => 3,
            };
        }
        self.prog.run_down(&mut ws.sets)
    }
}

/// `get.fitch.n.mts(x = snps, tree)`: Fitch parsimony score of every column
/// of `snps` (rows are matched to tips by label), parallel over loci.
pub fn fitch_n_subs(snps: &SnpMatrix, tree: &Tree, polytomies: Polytomies<'_>) -> Result<Vec<u32>> {
    let order = super::tip_row_order(tree, snps.row_names())?;
    let kernel = FitchKernel::new(tree, polytomies)?;
    let n = snps.n_rows();
    let data = snps.as_slice();
    let nt = order.len();
    Ok((0..snps.n_cols())
        .into_par_iter()
        .map_init(
            || (kernel.workspace(), vec![0u8; nt]),
            |(ws, buf), j| {
                let col = &data[j * n..(j + 1) * n];
                for (b, &o) in buf.iter_mut().zip(&order) {
                    *b = col[o];
                }
                kernel.score(buf, ws)
            },
        )
        .collect())
}

/// The `n.subs` vector built in `treeWAS()` from per-locus Fitch scores
/// (`table(n.subs)` filled into a dense vector indexed `1..max`).
///
/// Element `i - 1` is the number of loci with exactly `i` substitutions;
/// loci with 0 substitutions drop out (R's index starts at 1).  Returns an
/// error if no locus has a substitution (R fails with an obscure error).
pub fn n_subs_distribution(counts: &[u32]) -> Result<Vec<u64>> {
    let max = counts.iter().copied().max().unwrap_or(0) as usize;
    if max == 0 {
        return Err(Error::InvalidData(
            "no locus has a substitution (all Fitch scores are 0): cannot build n.subs".into(),
        ));
    }
    let mut v = vec![0u64; max];
    for &c in counts {
        if c > 0 {
            v[c as usize - 1] += 1;
        }
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse;

    #[test]
    fn distribution_drops_zero_and_fills_gaps() {
        let d = n_subs_distribution(&[0, 1, 1, 3, 0, 3, 3]).unwrap();
        assert_eq!(d, vec![2, 0, 3]);
        assert!(n_subs_distribution(&[0, 0]).is_err());
    }

    #[test]
    fn exact_polytomy_score_is_hartigan() {
        // star with children 0,0,1,1: polytomy costs 2 (R's random binary
        // resolution may report 1)
        let t = parse("(a:1,b:1,c:1,d:1);").unwrap();
        let k = FitchKernel::new(&t, Polytomies::Exact).unwrap();
        let mut ws = k.workspace();
        assert_eq!(k.score(&[0, 0, 1, 1], &mut ws), 2);
        assert_eq!(k.score(&[0, 0, 0, 1], &mut ws), 1);
        assert_eq!(k.score(&[0, 2, 1, 1], &mut ws), 1); // NA is a wildcard
        assert_eq!(k.score(&[2, 2, 1, 1], &mut ws), 0);
    }

    #[test]
    fn binary_tree_is_plain_fitch() {
        let t = parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
        let k = FitchKernel::new(&t, Polytomies::Exact).unwrap();
        let mut ws = k.workspace();
        assert_eq!(k.score(&[0, 1, 0, 1], &mut ws), 2);
        assert_eq!(k.score(&[0, 0, 1, 1], &mut ws), 1);
        assert_eq!(k.score(&[1, 1, 1, 1], &mut ws), 0);
    }

    #[test]
    fn random_resolution_rejects_big_polytomies() {
        let t = parse("(a:1,b:1,c:1,d:1);").unwrap();
        let mut rng = RRng::new(1);
        assert!(FitchKernel::new(&t, Polytomies::RRandom(&mut rng)).is_err());
    }
}
