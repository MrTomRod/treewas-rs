//! Null SNP simulation: a port of `snp.sim` (treeWAS), restricted to the way
//! the `treeWAS()` driver calls it
//! (`n.snps.assoc = 0`, `phen.loci = NULL`, no heatmap, no reconstruction).
//!
//! # Design
//!
//! The simulation is split into
//!
//! 1. a **sequential, RNG-consuming plan** ([`NullSimulation::plan`]): root
//!    genotype, number of substitutions per locus, the sampled edges of every
//!    locus and the redraw loop for loci that are not polymorphic.  It consumes
//!    R's random stream in exactly the order `snp.sim` does, so that the same
//!    `seed` gives the same simulation as R (bit for bit); and
//! 2. a **deterministic, parallel expansion** of single loci to tip / node
//!    states ([`NullSimulation::tips_into`], [`NullSimulation::nodes_into`],
//!    [`NullSimulation::to_matrix`]).
//!
//! The plan is compact: one root bit and one (sorted) list of edges per locus
//! (CSR layout); nothing of size `n_tips x n_snps` is ever needed unless the
//! caller asks for it.
//!
//! # Reproducibility vs. R
//!
//! With `seed = Some(s)` R calls `set.seed(s)` before the root draw, before
//! each `sample(loci.available, ..)`, before the Poisson draw / edge sampling
//! and `set.seed(s + i)` in redraw iteration `i`; all of this is replicated.
//! With `seed = None` R never reseeds and uses one continuous stream
//! ([`NullSimulation::plan_with_rng`] lets the caller supply that stream;
//! [`NullSimulation::plan`] draws a random initial seed, so R parity is then
//! meaningless).
//!
//! # R quirks and how they are handled
//!
//! * **Edge order of the propagation.**  R walks the edges in the order
//!   `x` = "sorted by parent id" ([`Tree::edges_by_parent`]), which is only a
//!   valid root-to-tip order if parents have smaller ids than children.  After
//!   `midpoint()` this often fails; R then copies the state of a parent that
//!   has not been computed yet (it still holds the root genome).  *Default*:
//!   a correct top-down order ([`Tree::edges_top_down`], identical to R
//!   whenever R's order is valid).  [`SimOptions::strict_r_edge_order`]
//!   reproduces R's behaviour exactly.
//! * **`max(n.mts) > l.edge` branch.**  In R this branch resets its result list
//!   inside the loop (`snps.loci <- list()`), so only the last locus survives
//!   and the result is garbage; the redraw loop uses sampling *with*
//!   replacement for *all* redrawn loci as soon as one of them has
//!   `n.mts > l.edge`, and then collapses repeated hits through a logical
//!   matrix.  *Here*: every locus with `n.mts > l.edge` is sampled with
//!   replacement, every other locus without (initial draw and redraws alike),
//!   loci are processed in order, and a branch hit `h` times flips the state
//!   `h` times (the repeat-handling code of `snp.sim` evidently intends this).
//!   Exact R parity is not available for such loci (it never occurs with
//!   distributions derived from Fitch counts on a tree with enough edges).
//! * **Zero-length edges** have probability 0.  R's `sample(.., replace =
//!   FALSE, prob)` stops with an error "too few positive probabilities" when a
//!   locus needs more substitutions than there are edges of positive length;
//!   this is mirrored ([`Error::InvalidArgument`]).
//! * **Never-polymorphic loci** make R loop forever; here
//!   [`SimOptions::max_redraw_iterations`] turns that into an error.
//! * **`sapply` shape changes.**  `sapply(.., which(snps.loci[e, ] == TRUE))`
//!   returns a vector/matrix instead of a list if every edge carries the same
//!   number of loci (e.g. a single redrawn locus that has a hit on every edge,
//!   or tiny inputs); R then indexes wrongly for a count > 1.  The intended
//!   per-edge lists are used here.
//! * **NA masking** (see [`NaMask`]): R's `sapply(.., which(is.na(snps[, e])))`
//!   returns a *matrix* when every real column has the same number (> 1) of
//!   `NA`s, and the following flat indexing then scrambles the pattern.  The
//!   intended recycling of the real columns' NA pattern is implemented.
//! * **Unassigned loci.**  `n.mts` starts as the sentinel 1111 for every locus.
//!   After the `round`ing/adjustment of `dist.prop` the counts sum to
//!   `n.snps`, so every locus is assigned and the sentinel cannot survive;
//!   this is checked and reported as an error if it ever did.
//!
//! No crate offers R's `sample`, `set.seed` or `rpois` streams, so the random
//! draws use [`crate::rng`]; the weighted draw without replacement is a
//! re-implementation of `ProbSampleNoReplace` that skips removed entries
//! instead of shifting arrays (same arithmetic, same draws, no allocation).

use rayon::prelude::*;

use crate::data::{NA, SnpMatrix};
use crate::error::{Error, Result};
use crate::rng::{Poisson, RRng, ReplaceTable, SortedProbs};
use crate::tree::{Order, Tree};

/// The `n.subs` argument of `snp.sim`.
#[derive(Clone, Debug, PartialEq)]
pub enum NSubs {
    /// A single unnamed number: Poisson parameter (`rpois` with zeros
    /// redrawn).
    Poisson(f64),
    /// A distribution: `counts[i]` loci with `names[i]` substitutions (as the
    /// `n.subs` vector computed from Fitch counts, names `1..k`).
    Distribution {
        /// Numbers of substitutions (the names of the R vector, 1-based).
        names: Vec<usize>,
        /// Weight / count for each name.
        counts: Vec<f64>,
    },
}

impl NSubs {
    /// A distribution whose entry `i` (0-based) is the weight of `i + 1`
    /// substitutions (names `"1"`, `"2"`, ...).
    pub fn from_counts(counts: Vec<f64>) -> NSubs {
        NSubs::Distribution {
            names: (1..=counts.len()).collect(),
            counts,
        }
    }

    /// A named distribution; names need not be aligned with positions (R then
    /// adds zeros for the missing names).
    pub fn from_named(names: Vec<usize>, counts: Vec<f64>) -> Result<NSubs> {
        if names.len() != counts.len() {
            return Err(Error::InvalidArgument(
                "n.subs names and counts differ in length".into(),
            ));
        }
        if names.contains(&0) {
            return Err(Error::InvalidArgument(
                "n.subs names must be positive integers".into(),
            ));
        }
        Ok(NSubs::Distribution { names, counts })
    }

    /// Dense `dist` vector indexed by `n.subs - 1` (R's `dist.new`).
    fn dense(&self) -> Result<Vec<f64>> {
        match self {
            NSubs::Poisson(_) => Err(Error::InvalidArgument("not a distribution".into())),
            NSubs::Distribution { names, counts } => {
                let aligned = names.iter().enumerate().all(|(i, &n)| n == i + 1);
                if aligned {
                    return Ok(counts.clone());
                }
                let mx = names.iter().copied().max().unwrap_or(0);
                let mut d = vec![0.0; mx];
                for (&n, &c) in names.iter().zip(counts) {
                    d[n - 1] = c; // R: dist.new[noms] <- dist (last duplicate wins)
                }
                Ok(d)
            }
        }
    }
}

/// Largest number of simulated loci accepted (memory guard: every locus costs
/// several bytes of plan and `8 × tests` bytes of scores).
pub const MAX_SIM_LOCI: usize = 1 << 31;

/// Largest Poisson mean accepted for the number of substitutions per locus.
pub const MAX_POISSON_MEAN: f64 = 1e6;

/// Options of [`NullSimulation::plan`].
#[derive(Clone, Copy, Debug)]
pub struct SimOptions {
    /// Reproduce R's (buggy after `midpoint()`) edge propagation order
    /// exactly.  Default `false`.
    pub strict_r_edge_order: bool,
    /// Give up (with an error) after this many redraw iterations of the
    /// polymorphism filter.  R loops forever.  Default 100 000.
    pub max_redraw_iterations: usize,
    /// `polyThres` (R: 0.01): minimum minor-allele frequency among the tips of
    /// a simulated locus, in `[0, 0.5)`.  A simulated locus needs at least
    /// `max(1, n.ind * poly_threshold)` copies of each allele; `0.0` disables
    /// the frequency cutoff while still requiring every simulated locus to be
    /// polymorphic (at least one copy of each allele).
    pub poly_threshold: f64,
}

impl Default for SimOptions {
    fn default() -> Self {
        SimOptions {
            strict_r_edge_order: false,
            max_redraw_iterations: 100_000,
            poly_threshold: 0.01,
        }
    }
}

/// One iteration of the redraw loop (`while(length(toRepeat) > 0)`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RedrawIteration {
    /// `seed.i` used for this iteration (`None` when simulating with a
    /// continuous stream).
    pub seed: Option<i32>,
    /// 0-based loci that were redrawn in this iteration (R's `toRepeat`).
    pub loci: Vec<u32>,
}

/// Reusable scratch space for expanding loci (no allocation per locus).
#[derive(Clone, Debug)]
pub struct Workspace {
    flip: Vec<u8>,
    node: Vec<u8>,
}

/// Compact plan of a null simulation: root state and mutated edges per locus.
///
/// Created by [`NullSimulation::plan`]; expands to genotypes on demand.
#[derive(Clone, Debug)]
pub struct NullSimulation {
    n_tips: usize,
    n_nodes: usize,
    n_edges: usize,
    n_snps: usize,
    tip_label: Vec<String>,
    root: Vec<u8>,
    n_mts: Vec<u32>,
    /// CSR offsets into `edges` (`n_snps + 1`).
    offsets: Vec<usize>,
    /// Sampled (0-based) edge ids per locus, sorted ascending, repeats kept.
    edges: Vec<u32>,
    /// Propagation order: `(parent, child, edge id)`.
    prop: Vec<(u32, u32, u32)>,
    redraws: Vec<RedrawIteration>,
}

/// Validate `SimOptions::poly_threshold` (`0.0 <= p < 0.5`, finite).
pub(crate) fn validate_poly_threshold(p: f64) -> Result<()> {
    if !p.is_finite() || !(0.0..0.5).contains(&p) {
        return Err(Error::InvalidArgument(format!(
            "poly_threshold must be finite and in [0, 0.5), got {p}"
        )));
    }
    Ok(())
}

/// Minimum minor-allele tip count for a simulated locus.
///
/// Enforces at least 1 copy of each allele so monomorphic loci are never
/// accepted (including when `poly_threshold == 0` or `n_tips * poly_threshold`
/// is below 1, where `< n_min` on integer tip counts is already equivalent to
/// `< 1.0`).
#[inline]
fn min_minor_count(n_tips: usize, poly_threshold: f64) -> f64 {
    (n_tips as f64 * poly_threshold).max(1.0)
}

/// `Tip` sums outside `[n_min, n_ind - n_min]` are redrawn.
#[inline]
fn is_monomorphic(csum: usize, n_ind: usize, n_min: f64) -> bool {
    (csum as f64) < n_min || (csum as f64) > (n_ind as f64 - n_min)
}

/// Precomputed DFS-preorder tip intervals `[lo, hi)` for every edge of a tree.
///
/// Numbering tips in DFS preorder makes the tips below any edge `e` a
/// contiguous half-open interval `[lo_e, hi_e)`.  Because XOR flips parity
/// mod 2, a tip differs from the root iff it is covered by an odd number of
/// hit-edge intervals (repeated hits on the same edge cancel automatically).
struct EdgeIntervals {
    intervals: Vec<(u32, u32)>,
}

impl EdgeIntervals {
    fn from_tree(tree: &Tree) -> EdgeIntervals {
        let n_nodes = tree.n_nodes();
        let ch = tree.children();
        let mut tin = vec![0u32; n_nodes];
        let mut tout = vec![0u32; n_nodes];
        let mut next_tip = 0u32;
        // Iterative DFS to avoid stack overflow on deep/unbalanced trees.
        let mut stack: Vec<(u32, usize)> = Vec::with_capacity(n_nodes);
        stack.push((tree.root(), 0));
        while let Some((v, j)) = stack.last_mut() {
            let v = *v;
            let vu = v as usize;
            if *j == 0 {
                tin[vu] = next_tip;
                if tree.is_tip(v) {
                    next_tip += 1;
                }
            }
            if *j < ch[vu].len() {
                let c = ch[vu][*j];
                *j += 1;
                stack.push((c, 0));
            } else {
                tout[vu] = next_tip;
                stack.pop();
            }
        }
        debug_assert_eq!(next_tip as usize, tree.n_tips);
        let intervals = tree
            .edge
            .iter()
            .map(|&[_, c]| (tin[c as usize], tout[c as usize]))
            .collect();
        EdgeIntervals { intervals }
    }

    /// Number of tips whose state is `root ^ 1` when the edges in `hits` are
    /// mutated (duplicate edge ids cancel mod 2).
    ///
    /// For any tip position `x`, its coverage count is
    /// `#{lo <= x} - #{hi <= x} ≡ #{lo <= x} + #{hi <= x} (mod 2)`.
    /// Sorting all `2k` endpoints `p_0 <= ... <= p_{2k-1}`, the odd-covered
    /// region is precisely the union of `[p_{2j}, p_{2j+1})`.
    #[inline]
    fn flipped_tip_count(&self, hits: &[u32], endpoints: &mut Vec<u32>) -> usize {
        match hits.len() {
            0 => 0,
            1 => {
                let (lo, hi) = self.intervals[hits[0] as usize];
                (hi - lo) as usize
            }
            2 => {
                let (a, b) = self.intervals[hits[0] as usize];
                let (c, d) = self.intervals[hits[1] as usize];
                let mut pts = [a, b, c, d];
                pts.sort_unstable();
                ((pts[1] - pts[0]) + (pts[3] - pts[2])) as usize
            }
            _ => {
                endpoints.clear();
                for &e in hits {
                    let (lo, hi) = self.intervals[e as usize];
                    endpoints.push(lo);
                    endpoints.push(hi);
                }
                endpoints.sort_unstable();
                let mut sum = 0usize;
                for &[lo, hi] in endpoints.as_chunks::<2>().0 {
                    sum += (hi - lo) as usize;
                }
                sum
            }
        }
    }

    /// Tip sum (number of tips in state 1) for a locus with `root` in `{0, 1}`
    /// and mutated edges `hits`.
    #[inline]
    fn tip_sum(&self, hits: &[u32], root: u8, n_tips: usize, endpoints: &mut Vec<u32>) -> usize {
        let flipped = self.flipped_tip_count(hits, endpoints);
        if root == 0 { flipped } else { n_tips - flipped }
    }
}

/// Seed used when none is given (non-reproducible).
pub(crate) fn random_seed() -> i32 {
    use std::time::{SystemTime, UNIX_EPOCH};
    let t = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(12345);
    let local = 0u8;
    let addr = &local as *const u8 as usize as u128;
    let mut h = t ^ (addr << 17) ^ 0x9E37_79B9_7F4A_7C15;
    h ^= h >> 31;
    h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h ^= h >> 29;
    (h as u32 & 0x7fff_ffff) as i32
}

/// A fresh seed for runs that were not given one: any `u64` for
/// [`Mode::Native`](crate::pipeline::Mode::Native), a non-negative `i32` for
/// the R modes (`r_mode`).  Not reproducible by design; callers report it.
#[doc(hidden)]
pub fn draw_seed(r_mode: bool) -> u64 {
    if r_mode {
        random_seed() as u64
    } else {
        ((random_seed() as u64) << 32) | random_seed() as u64
    }
}

/// Per-plan sampler for the edges of a locus.
struct EdgeSampler {
    /// Normalised, descending-sorted probabilities and permutation
    /// (as `ProbSampleNoReplace` after `revsort`).
    p: Vec<f64>,
    perm: Vec<u32>,
    n: usize,
    n_positive: usize,
    /// With-replacement table (lazily built: only needed for `n.mts > l.edge`).
    table: Option<ReplaceTable>,
    probs_raw: Vec<f64>,
    removed: Vec<usize>,
}

impl EdgeSampler {
    fn new(edge_length: &[f64]) -> Result<EdgeSampler> {
        let sp = SortedProbs::new(edge_length)?;
        let (p, perm, n_positive) = sp.parts();
        Ok(EdgeSampler {
            n: p.len(),
            p: p.to_vec(),
            perm: perm.iter().map(|&v| v as u32).collect(),
            n_positive,
            table: None,
            probs_raw: edge_length.to_vec(),
            removed: Vec::new(),
        })
    }

    /// `sample(1:l.edge, k, replace = FALSE, prob = edge.length)` (sorted
    /// result appended to `out`).
    fn draw_no_replace(&mut self, rng: &mut RRng, k: usize, out: &mut Vec<u32>) -> Result<()> {
        if k > self.n {
            return Err(Error::InvalidArgument(
                "cannot take a sample larger than the population when 'replace = FALSE'".into(),
            ));
        }
        if k > self.n_positive {
            return Err(Error::InvalidArgument(
                "too few positive probabilities: a locus needs more substitutions than the tree \
                 has edges of positive length"
                    .into(),
            ));
        }
        let start = out.len();
        self.removed.clear(); // sorted positions removed so far
        let mut totalmass = 1.0f64;
        for i in 0..k {
            let remaining = self.n - i;
            let rt = totalmass * rng.unif_rand();
            let mut mass = 0.0;
            let mut c = 0usize; // compact index among remaining
            let mut pos = 0usize;
            let mut r = 0usize; // pointer into removed
            let sel = loop {
                if r < self.removed.len() && self.removed[r] == pos {
                    r += 1;
                    pos += 1;
                    continue;
                }
                if c + 1 >= remaining {
                    break pos; // last remaining element: taken without test
                }
                mass += self.p[pos];
                if rt <= mass {
                    break pos;
                }
                c += 1;
                pos += 1;
            };
            out.push(self.perm[sel]);
            totalmass -= self.p[sel];
            let ins = self.removed.partition_point(|&x| x < sel);
            self.removed.insert(ins, sel);
        }
        out[start..].sort_unstable();
        Ok(())
    }

    /// `sample(1:l.edge, k, replace = TRUE, prob = edge.length)` (sorted
    /// result appended to `out`).
    fn draw_replace(&mut self, rng: &mut RRng, k: usize, out: &mut Vec<u32>) -> Result<()> {
        if self.table.is_none() {
            self.table = Some(ReplaceTable::new(&self.probs_raw)?);
        }
        let start = out.len();
        if let Some(t) = &self.table {
            out.extend(rng.sample_table(t, k).into_iter().map(|v| v as u32));
        }
        out[start..].sort_unstable();
        Ok(())
    }

    fn draw(&mut self, rng: &mut RRng, k: usize, out: &mut Vec<u32>) -> Result<()> {
        if k > self.n {
            self.draw_replace(rng, k, out)
        } else {
            self.draw_no_replace(rng, k, out)
        }
    }
}

/// `round()` of R >= 4.0.0 for `digits = 0`: round half to even.
#[inline]
fn r_round(x: f64) -> f64 {
    x.round_ties_even()
}

/// The `dist.prop` computation of `snp.sim`, including the adjustment of the
/// largest entry and the trimming of trailing zeros.
fn dist_prop(dist: &[f64], gen_size: usize) -> Result<Vec<usize>> {
    let sum: f64 = dist.iter().sum();
    if !(sum.is_finite() && sum > 0.0) || dist.iter().any(|&d| d < 0.0 || !d.is_finite()) {
        return Err(Error::InvalidArgument(
            "n.subs distribution must be non-negative with a positive sum".into(),
        ));
    }
    let g = gen_size as f64;
    let mut dp: Vec<f64> = dist.iter().map(|&d| r_round((d / sum) * g)).collect();
    let total: f64 = dp.iter().sum();
    if total != g {
        // which.max: first maximum
        let mut m = 0;
        for (i, &v) in dp.iter().enumerate() {
            if v > dp[m] {
                m = i;
            }
        }
        if total < g {
            dp[m] += g - total;
        } else {
            dp[m] -= total - g;
        }
    }
    while dp.last().is_some_and(|&v| v == 0.0) {
        dp.pop();
    }
    if dp.is_empty() || dp.iter().any(|&v| v < 0.0) {
        return Err(Error::InvalidArgument(
            "n.subs distribution yields an invalid count of loci per number of substitutions"
                .into(),
        ));
    }
    Ok(dp.into_iter().map(|v| v as usize).collect())
}

impl NullSimulation {
    /// Plan a null simulation of `n_snps` loci on `tree` (the call
    /// `snp.sim(n.snps, n.subs, n.snps.assoc = 0, tree = tree, seed = seed)`
    /// made by `treeWAS()` after its own `set.seed(seed)`).
    ///
    /// The tree is put in pruningwise order first (as `snp.sim` does), so edge
    /// ids in the plan refer to the pruningwise tree.  With `seed = None` a
    /// random initial seed is drawn (no R parity) and R's continuous-stream
    /// semantics (no reseeding) apply.
    pub fn plan(
        tree: &Tree,
        n_snps: usize,
        n_subs: &NSubs,
        seed: Option<i32>,
        opts: &SimOptions,
    ) -> Result<NullSimulation> {
        let mut rng = RRng::new(seed.unwrap_or_else(random_seed));
        Self::plan_with_rng(tree, n_snps, n_subs, seed, opts, &mut rng)
    }

    /// Like [`NullSimulation::plan`] but with a caller-supplied generator.
    ///
    /// With `seed = Some(s)` the generator is reseeded exactly where R calls
    /// `set.seed`; with `seed = None` it is never reseeded, so e.g. calling
    /// `rng.set_seed(s)` once beforehand emulates `set.seed(s);
    /// snp.sim(seed = NULL)`.
    pub fn plan_with_rng(
        tree: &Tree,
        n_snps: usize,
        n_subs: &NSubs,
        seed: Option<i32>,
        opts: &SimOptions,
        rng: &mut RRng,
    ) -> Result<NullSimulation> {
        let mut tree = tree.clone();
        tree.reorder(Order::Pruningwise)?;
        let n_tips = tree.n_tips;
        let n_edges = tree.n_edges();
        let n_nodes = tree.n_nodes();
        if n_snps == 0 {
            return Err(Error::InvalidArgument("n_snps must be positive".into()));
        }
        if n_snps > MAX_SIM_LOCI {
            return Err(Error::InvalidArgument(format!(
                "n_snps_sim = {n_snps} is too large (limit {MAX_SIM_LOCI})"
            )));
        }
        validate_poly_threshold(opts.poly_threshold)?;
        let reseed = |rng: &mut RRng| {
            if let Some(s) = seed {
                rng.set_seed(s);
            }
        };

        // ---- root genotype
        reseed(rng);
        let root: Vec<u8> = rng
            .sample_bool_replace(n_snps)
            .into_iter()
            .map(u8::from)
            .collect();

        // ---- n.mts
        let n_mts: Vec<u32> = match n_subs {
            NSubs::Poisson(mu) => Self::poisson_n_mts(rng, seed, n_snps, *mu)?,
            dist @ NSubs::Distribution { .. } => {
                Self::distribution_n_mts(rng, seed, n_snps, &dist.dense()?)?
            }
        };

        // ---- propagation order
        let order = if opts.strict_r_edge_order {
            tree.edges_by_parent()
        } else {
            tree.edges_top_down()
        };
        let prop: Vec<(u32, u32, u32)> = order
            .iter()
            .map(|&e| (tree.edge[e as usize][0], tree.edge[e as usize][1], e))
            .collect();

        // ---- CSR layout (fixed: each locus keeps exactly n.mts entries)
        let mut offsets = Vec::with_capacity(n_snps + 1);
        let mut acc = 0usize;
        offsets.push(0);
        for &m in &n_mts {
            acc += m as usize;
            offsets.push(acc);
        }

        let mut sampler = EdgeSampler::new(&tree.edge_length)?;

        // ---- initial draw (one continuous stream after one reseed)
        reseed(rng);
        let mut edges: Vec<u32> = Vec::with_capacity(acc);
        for &m in &n_mts {
            sampler.draw(rng, m as usize, &mut edges)?;
        }

        let mut sim = NullSimulation {
            n_tips,
            n_nodes,
            n_edges,
            n_snps,
            tip_label: tree.tip_label.clone(),
            root,
            n_mts,
            offsets,
            edges,
            prop,
            redraws: Vec::new(),
        };

        // ---- polymorphism filter / redraw loop
        let n_min = min_minor_count(n_tips, opts.poly_threshold);
        // Exact top-down propagation matches DFS tip intervals; only
        // `strict_r_edge_order` on a midpoint tree with invalid parent order
        // needs the buggy propagation loop.
        let intervals = (!opts.strict_r_edge_order || tree.parent_ids_precede_children())
            .then(|| EdgeIntervals::from_tree(&tree));
        let mut to_repeat: Vec<u32> = sim.non_polymorphic(None, n_min, intervals.as_ref());
        let mut seed_i = seed;
        let mut scratch: Vec<u32> = Vec::new();
        while !to_repeat.is_empty() {
            if sim.redraws.len() >= opts.max_redraw_iterations {
                return Err(Error::InvalidArgument(format!(
                    "{} loci are still not polymorphic after {} redraw iterations \
                     (e.g. locus {}, n.subs = {}); the tree probably cannot make them polymorphic \
                     (R would loop forever)",
                    to_repeat.len(),
                    opts.max_redraw_iterations,
                    to_repeat[0] + 1,
                    sim.n_mts[to_repeat[0] as usize]
                )));
            }
            if let Some(s) = seed_i {
                let next = s.checked_add(1).ok_or_else(|| {
                    Error::InvalidArgument("seed overflow in the redraw loop".into())
                })?;
                seed_i = Some(next);
                rng.set_seed(next);
            }
            sim.redraws.push(RedrawIteration {
                seed: seed_i,
                loci: to_repeat.clone(),
            });
            for &l in &to_repeat {
                let l = l as usize;
                scratch.clear();
                sampler.draw(rng, sim.n_mts[l] as usize, &mut scratch)?;
                sim.edges[sim.offsets[l]..sim.offsets[l + 1]].copy_from_slice(&scratch);
            }
            to_repeat = sim.non_polymorphic(Some(&to_repeat), n_min, intervals.as_ref());
        }
        Ok(sim)
    }

    /// **Native** null simulation: the same statistical model as
    /// [`NullSimulation::plan`] (root genome uniform; the number of
    /// substitutions per locus allocated in exact proportion to `n_subs`; each
    /// locus's substitutions placed on distinct edges with probability
    /// proportional to branch length, successively without replacement; loci
    /// that are not polymorphic at the tips redrawn), but with independent
    /// per-locus random streams instead of R's single reseeded Mersenne Twister.
    ///
    /// * Generator: ChaCha8 ([`rand_chacha`]); the stream of every random
    ///   quantity is keyed by `(seed, stage, locus, attempt)` through a
    ///   SplitMix64 hash, so the result depends on the seed only, **not on the
    ///   number of threads or on chunking**, and loci are generated in
    ///   parallel.  (Upstream `snp.sim` calls `set.seed(seed)` again before each
    ///   stage, so its stages reuse the same uniform stream and are correlated;
    ///   the streams here are independent.)
    /// * Edge choice: sequential sampling without replacement with
    ///   probabilities `∝ edge length` (the distribution of R's
    ///   `sample(prob = , replace = FALSE)`): draws from the full distribution
    ///   rejecting edges already chosen (exactly the conditional distribution of
    ///   the next draw) while `k` is small relative to the number of edges, and
    ///   the Efraimidis–Spirakis exponential-keys method (the `k` smallest
    ///   `Exp(1)/w`, which has the same law as successive sampling; Efraimidis &
    ///   Spirakis 2006) otherwise.  A locus needing more substitutions than
    ///   there are edges is sampled with replacement (multinomial).
    /// * The class sizes of `n_subs` are the deterministic rounded proportions
    ///   of R; which loci fall in which class is a seeded random permutation.
    pub fn plan_native(
        tree: &Tree,
        n_snps: usize,
        n_subs: &NSubs,
        seed: u64,
        opts: &SimOptions,
    ) -> Result<NullSimulation> {
        use crate::native_rng::{stream, uniform};
        use rand_distr::{Distribution, Poisson};
        let mut tree = tree.clone();
        tree.reorder(Order::Pruningwise)?;
        let n_tips = tree.n_tips;
        let n_edges = tree.n_edges();
        let n_nodes = tree.n_nodes();
        if n_snps == 0 {
            return Err(Error::InvalidArgument("n_snps must be positive".into()));
        }
        if n_snps > MAX_SIM_LOCI {
            return Err(Error::InvalidArgument(format!(
                "n_snps_sim = {n_snps} is too large (limit {MAX_SIM_LOCI})"
            )));
        }
        validate_poly_threshold(opts.poly_threshold)?;
        let positive: Vec<f64> = tree.edge_length.clone();
        let n_positive = positive.iter().filter(|&&w| w > 0.0).count();
        if n_positive == 0 || positive.iter().any(|w| !w.is_finite() || *w < 0.0) {
            return Err(Error::InvalidArgument(
                "the tree needs at least one edge of positive length".into(),
            ));
        }
        // ---- substitutions per locus
        let mut n_mts: Vec<u32> = Vec::new();
        n_mts
            .try_reserve_exact(n_snps)
            .map_err(|_| Error::InvalidArgument("not enough memory for the simulation".into()))?;
        n_mts.resize(n_snps, 0);
        match n_subs {
            NSubs::Poisson(mu) => {
                if !(mu.is_finite() && *mu > 0.0 && *mu <= MAX_POISSON_MEAN) {
                    return Err(Error::InvalidArgument(format!(
                        "the Poisson mean must be positive and at most {MAX_POISSON_MEAN}"
                    )));
                }
                let pois = Poisson::new(*mu)
                    .map_err(|e| Error::InvalidArgument(format!("Poisson mean: {e}")))?;
                n_mts.par_iter_mut().enumerate().for_each(|(l, m)| {
                    let mut rng = stream(seed, 3, l as u64, 0);
                    loop {
                        let v = pois.sample(&mut rng);
                        if v >= 1.0 {
                            *m = v as u32;
                            break;
                        }
                    }
                });
            }
            dist @ NSubs::Distribution { .. } => {
                let dp = dist_prop(&dist.dense()?, n_snps)?;
                // seeded random permutation of the loci, classes assigned in order
                let mut perm: Vec<u32> = (0..n_snps as u32).collect();
                let mut rng = stream(seed, 2, 0, 0);
                for i in (1..perm.len()).rev() {
                    let j = (uniform(&mut rng) * (i + 1) as f64) as usize;
                    perm.swap(i, j.min(i));
                }
                let mut pos = 0usize;
                for (j, &cnt) in dp.iter().enumerate() {
                    for &l in &perm[pos..pos + cnt] {
                        n_mts[l as usize] = (j + 1) as u32;
                    }
                    pos += cnt;
                }
                if pos != n_snps {
                    return Err(Error::InvalidArgument(
                        "internal error: class sizes do not add up to the number of loci".into(),
                    ));
                }
            }
        }
        // size guard (CSR plan: 4 bytes per substitution)
        let total: u64 = n_mts.iter().map(|&m| m as u64).sum();
        if total > (1u64 << 30) {
            return Err(Error::InvalidArgument(format!(
                "the simulation would need {total} substitutions in total (limit 2^30): \
                 reduce n_snps_sim or n.subs"
            )));
        }
        let order = tree.edges_top_down();
        let prop: Vec<(u32, u32, u32)> = order
            .iter()
            .map(|&e| (tree.edge[e as usize][0], tree.edge[e as usize][1], e))
            .collect();
        let intervals = EdgeIntervals::from_tree(&tree);
        let wi = rand::distr::weighted::WeightedIndex::new(&positive)
            .map_err(|e| Error::InvalidArgument(format!("edge lengths: {e}")))?;
        let pos_edges: Vec<u32> = (0..n_edges as u32)
            .filter(|&e| positive[e as usize] > 0.0)
            .collect();
        let n_min = min_minor_count(n_tips, opts.poly_threshold);
        let max_attempts = opts.max_redraw_iterations.max(1);
        let per_locus: Vec<Result<(u8, Vec<u32>)>> = (0..n_snps)
            .into_par_iter()
            .map_init(Vec::<u32>::new, |endpoints, l| {
                let k = n_mts[l] as usize;
                let root = u8::from(uniform(&mut stream(seed, 0, l as u64, 0)) < 0.5);
                let mut hits: Vec<u32> = Vec::with_capacity(k);
                for attempt in 0..max_attempts as u64 {
                    let mut rng = stream(seed, 1, l as u64, attempt);
                    hits.clear();
                    if k > n_edges {
                        for _ in 0..k {
                            hits.push(wi.sample(&mut rng) as u32);
                        }
                    } else if k > n_positive {
                        return Err(Error::InvalidArgument(
                            "too few positive-length edges: a locus needs more substitutions \
                             than the tree has edges of positive length"
                                .into(),
                        ));
                    } else if k * 4 <= n_positive {
                        while hits.len() < k {
                            let e = wi.sample(&mut rng) as u32;
                            if !hits.contains(&e) {
                                hits.push(e);
                            }
                        }
                    } else {
                        let mut keys: Vec<(f64, u32)> = pos_edges
                            .iter()
                            .map(|&e| {
                                let u = uniform(&mut rng).max(f64::MIN_POSITIVE);
                                (-u.ln() / positive[e as usize], e)
                            })
                            .collect();
                        keys.sort_by(|a, b| a.0.total_cmp(&b.0));
                        hits.extend(keys[..k].iter().map(|x| x.1));
                    }
                    // O(k log k) tip sum (O(1) for k <= 2) via DFS-interval odd-coverage sweep
                    let csum = intervals.tip_sum(&hits, root, n_tips, endpoints);
                    if !is_monomorphic(csum, n_tips, n_min) {
                        hits.sort_unstable();
                        return Ok((root, hits));
                    }
                }
                Err(Error::InvalidArgument(format!(
                    "locus {} is still not polymorphic after {max_attempts} redraws \
                     (n.subs = {k}); the tree probably cannot make it polymorphic",
                    l + 1
                )))
            })
            .collect();
        let mut root = Vec::with_capacity(n_snps);
        let mut offsets = Vec::with_capacity(n_snps + 1);
        let mut edges: Vec<u32> = Vec::new();
        edges.try_reserve_exact(total as usize).map_err(|_| {
            Error::InvalidArgument("not enough memory for the simulation plan".into())
        })?;
        offsets.push(0);
        for r in per_locus {
            let (rt, h) = r?;
            root.push(rt);
            edges.extend_from_slice(&h);
            offsets.push(edges.len());
        }
        Ok(NullSimulation {
            n_tips,
            n_nodes,
            n_edges,
            n_snps,
            tip_label: tree.tip_label.clone(),
            root,
            n_mts,
            offsets,
            edges,
            prop,
            redraws: Vec::new(),
        })
    }

    /// `rpois(n, lambda)` with zero rejection (`n.subs` of length one without
    /// names).
    fn poisson_n_mts(
        rng: &mut RRng,
        seed: Option<i32>,
        n_snps: usize,
        mu: f64,
    ) -> Result<Vec<u32>> {
        if !(mu.is_finite() && mu > 0.0 && mu <= MAX_POISSON_MEAN) {
            return Err(Error::InvalidArgument(format!(
                "the Poisson parameter must be positive (R would loop forever) and at most {MAX_POISSON_MEAN}"
            )));
        }
        let mut pois = Poisson::new(mu)?;
        if let Some(s) = seed {
            rng.set_seed(s);
        }
        let mut n_mts: Vec<u64> = (0..n_snps).map(|_| pois.sample(rng)).collect();
        if n_mts.contains(&0) {
            let mut seed_i = seed;
            for v in n_mts.iter_mut() {
                let mut tries = 0usize;
                while *v == 0 {
                    if let Some(s) = seed_i {
                        let next = s.checked_add(1).ok_or_else(|| {
                            Error::InvalidArgument("seed overflow in the Poisson loop".into())
                        })?;
                        seed_i = Some(next);
                        rng.set_seed(next);
                    }
                    *v = pois.sample(rng);
                    tries += 1;
                    if tries > 10_000_000 {
                        return Err(Error::InvalidArgument(
                            "Poisson parameter too small: cannot draw a positive number of \
                             substitutions"
                                .into(),
                        ));
                    }
                }
            }
        }
        n_mts
            .into_iter()
            .map(|v| {
                u32::try_from(v)
                    .map_err(|_| Error::InvalidArgument("Poisson draw too large".into()))
            })
            .collect()
    }

    /// `dist.prop` and the assignment of loci to numbers of substitutions.
    fn distribution_n_mts(
        rng: &mut RRng,
        seed: Option<i32>,
        n_snps: usize,
        dist: &[f64],
    ) -> Result<Vec<u32>> {
        let dp = dist_prop(dist, n_snps)?;
        const UNASSIGNED: u32 = 1111;
        let mut n_mts = vec![UNASSIGNED; n_snps];
        let mut available: Vec<u32> = (0..n_snps as u32).collect();
        for (j, &cnt) in dp.iter().enumerate() {
            if cnt == 0 {
                continue;
            }
            let selected: Vec<u32> = if available.len() > 1 {
                if let Some(s) = seed {
                    rng.set_seed(s);
                }
                let idx = rng.sample_int(available.len(), cnt)?;
                let mut gone = vec![false; available.len()];
                let sel: Vec<u32> = idx
                    .iter()
                    .map(|&i| {
                        gone[i] = true;
                        available[i]
                    })
                    .collect();
                let mut it = gone.iter();
                available.retain(|_| !*it.next().unwrap_or(&false));
                sel
            } else {
                // R: only one locus left -> take it (without sampling)
                std::mem::take(&mut available)
            };
            for l in selected {
                n_mts[l as usize] = (j + 1) as u32;
            }
        }
        if n_mts.contains(&UNASSIGNED) {
            return Err(Error::InvalidArgument(
                "internal error: some loci were not assigned a number of substitutions".into(),
            ));
        }
        Ok(n_mts)
    }

    /// Loci (ascending) among `subset` (or all) whose tip sum violates the
    /// polymorphism threshold.
    fn non_polymorphic(
        &self,
        subset: Option<&[u32]>,
        n_min: f64,
        intervals: Option<&EdgeIntervals>,
    ) -> Vec<u32> {
        let n_ind = self.n_tips;
        if let Some(iv) = intervals {
            let check = |endpoints: &mut Vec<u32>, l: u32| -> Option<u32> {
                let s = iv.tip_sum(
                    self.edges(l as usize),
                    self.root[l as usize],
                    n_ind,
                    endpoints,
                );
                is_monomorphic(s, n_ind, n_min).then_some(l)
            };
            return match subset {
                None => (0..self.n_snps as u32)
                    .into_par_iter()
                    .with_min_len(256)
                    .map_init(Vec::<u32>::new, |ep, l| check(ep, l))
                    .flatten()
                    .collect(),
                Some(sub) => sub
                    .par_iter()
                    .with_min_len(64)
                    .map_init(Vec::<u32>::new, |ep, &l| check(ep, l))
                    .flatten()
                    .collect(),
            };
        }
        let check = |ws: &mut Workspace, l: u32| -> Option<u32> {
            let s = self.tip_sum(l as usize, ws);
            is_monomorphic(s, n_ind, n_min).then_some(l)
        };
        match subset {
            None => (0..self.n_snps as u32)
                .into_par_iter()
                .with_min_len(256)
                .map_init(|| self.workspace(), |ws, l| check(ws, l))
                .flatten()
                .collect(),
            Some(sub) => sub
                .par_iter()
                .with_min_len(64)
                .map_init(|| self.workspace(), |ws, &l| check(ws, l))
                .flatten()
                .collect(),
        }
    }

    // ------------------------------------------------------------------
    // accessors
    // ------------------------------------------------------------------

    /// Number of simulated loci.
    pub fn n_snps(&self) -> usize {
        self.n_snps
    }

    /// Number of tips (rows of the simulated matrix).
    pub fn n_tips(&self) -> usize {
        self.n_tips
    }

    /// Number of nodes (tips + internal nodes).
    pub fn n_nodes(&self) -> usize {
        self.n_nodes
    }

    /// Number of edges of the (pruningwise) tree.
    pub fn n_edges(&self) -> usize {
        self.n_edges
    }

    /// Root genotype per locus (`gen.root`, 1 = `TRUE`).
    pub fn root(&self) -> &[u8] {
        &self.root
    }

    /// Number of substitutions per locus (`n.mts`).
    pub fn n_mts(&self) -> &[u32] {
        &self.n_mts
    }

    /// 0-based edges (rows of the pruningwise tree) hit by `locus`, sorted;
    /// a branch hit several times appears several times.
    pub fn edges(&self, locus: usize) -> &[u32] {
        &self.edges[self.offsets[locus]..self.offsets[locus + 1]]
    }

    /// The redraw iterations of the polymorphism filter, in order.
    pub fn redraws(&self) -> &[RedrawIteration] {
        &self.redraws
    }

    /// Loci that failed the polymorphism filter in the first pass.
    pub fn initial_non_polymorphic(&self) -> &[u32] {
        self.redraws.first().map_or(&[], |r| &r.loci)
    }

    /// Tip labels of the tree (row names of [`NullSimulation::to_matrix`]).
    pub fn tip_labels(&self) -> &[String] {
        &self.tip_label
    }

    // ------------------------------------------------------------------
    // expansion
    // ------------------------------------------------------------------

    /// Allocate a scratch [`Workspace`] for this simulation.
    pub fn workspace(&self) -> Workspace {
        Workspace {
            flip: vec![0; self.n_edges],
            node: vec![0; self.n_nodes],
        }
    }

    /// State of every node (tips first, then internal nodes by id) for
    /// `locus` (`out.len() == n_nodes`).  Allocation free.
    pub fn nodes_into(&self, locus: usize, out: &mut [u8], ws: &mut Workspace) {
        let root = self.root[locus];
        let hits = &self.edges[self.offsets[locus]..self.offsets[locus + 1]];
        // all nodes start with the root genome (also what makes R's strict
        // order reproducible: not-yet-computed parents hold the root state)
        out.fill(root);
        for &e in hits {
            ws.flip[e as usize] ^= 1;
        }
        for &(p, c, e) in &self.prop {
            out[c as usize] = out[p as usize] ^ ws.flip[e as usize];
        }
        for &e in hits {
            ws.flip[e as usize] = 0;
        }
    }

    /// State of every tip for `locus` (`out.len() == n_tips`).  Allocation
    /// free.
    pub fn tips_into(&self, locus: usize, out: &mut [u8], ws: &mut Workspace) {
        let mut node = std::mem::take(&mut ws.node);
        self.nodes_into(locus, &mut node, ws);
        out.copy_from_slice(&node[..self.n_tips]);
        ws.node = node;
    }

    /// Number of tips in state 1 for `locus`.
    pub fn tip_sum(&self, locus: usize, ws: &mut Workspace) -> usize {
        let mut node = std::mem::take(&mut ws.node);
        self.nodes_into(locus, &mut node, ws);
        let s = node[..self.n_tips].iter().map(|&v| v as usize).sum();
        ws.node = node;
        s
    }

    /// Tip genotypes of all loci as a [`SnpMatrix`] (parallel), column names
    /// `"1"..="n"`.  `row_names` as given to `snp.sim`: `None` uses the tip
    /// labels; names that are a permutation of the tip labels are reordered
    /// to tip order (as R does).
    pub fn to_matrix(&self, row_names: Option<&[String]>) -> Result<SnpMatrix> {
        let rows = self.resolve_row_names(row_names)?;
        let mut data = vec![0u8; self.n_tips * self.n_snps];
        data.par_chunks_mut(self.n_tips).enumerate().for_each_init(
            || self.workspace(),
            |ws, (l, col)| self.tips_into(l, col, ws),
        );
        let cols = (1..=self.n_snps).map(|i| i.to_string()).collect();
        SnpMatrix::new(rows, cols, data)
    }

    /// Row names as `snp.sim` assigns them.
    fn resolve_row_names(&self, row_names: Option<&[String]>) -> Result<Vec<String>> {
        match row_names {
            None => Ok(self.tip_label.clone()),
            Some(rn) => {
                if rn.len() != self.n_tips {
                    return Err(Error::InvalidArgument(format!(
                        "row names have length {} but the tree has {} tips",
                        rn.len(),
                        self.n_tips
                    )));
                }
                let mut a: Vec<&String> = rn.iter().collect();
                let mut b: Vec<&String> = self.tip_label.iter().collect();
                a.sort();
                b.sort();
                if a == b {
                    Ok(self.tip_label.clone())
                } else {
                    Ok(rn.to_vec())
                }
            }
        }
    }
}

/// The NA pattern the `treeWAS()` driver copies from the real SNPs onto the
/// simulated ones: simulated column `j` gets the NA rows of real column
/// `j mod n_real_cols` (R: `rep(NA.tab, ceiling(..))[1:ncol(snps.sim)]`).
///
/// R builds `NA.tab` with `sapply(.., which(is.na(snps[, e])))`, which returns
/// a matrix instead of a list when every column has the same number (> 1) of
/// missing values; its flat indexing then yields a wrong pattern.  This type
/// implements the intended recycling.
#[derive(Clone, Debug)]
pub struct NaMask {
    n_rows: usize,
    offsets: Vec<usize>,
    rows: Vec<u32>,
}

impl NaMask {
    /// Collect the NA rows of every column of the real (cleaned) matrix.
    pub fn new(real: &SnpMatrix) -> NaMask {
        let mut offsets = vec![0];
        let mut rows = Vec::new();
        for col in real.cols() {
            for (i, &v) in col.iter().enumerate() {
                if v == NA {
                    rows.push(i as u32);
                }
            }
            offsets.push(rows.len());
        }
        NaMask {
            n_rows: real.n_rows(),
            offsets,
            rows,
        }
    }

    /// `true` if the real data has no NA (R skips the masking then).
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// Number of rows of the real matrix the mask was built from.
    pub fn n_rows(&self) -> usize {
        self.n_rows
    }

    /// Mask one simulated column (`sim_locus` = its 0-based column index in
    /// the simulated data, i.e. before any chunking).
    pub fn apply_to_col(&self, col: &mut [u8], sim_locus: usize) {
        let n_real = self.offsets.len() - 1;
        if n_real == 0 {
            return;
        }
        let j = sim_locus % n_real;
        for &r in &self.rows[self.offsets[j]..self.offsets[j + 1]] {
            if let Some(v) = col.get_mut(r as usize) {
                *v = NA;
            }
        }
    }
}

/// Strict-R version of [`apply_na_mask`]: reproduces the driver exactly,
/// including the scrambled pattern R produces when every real column has the
/// same number (> 1) of missing values (`sapply` then returns a matrix whose
/// flat, column-major indexing is used as if it were a list).  Identical to
/// [`apply_na_mask`] in all other cases.
pub fn apply_na_mask_strict_r(sim: &mut SnpMatrix, real: &SnpMatrix) -> Result<()> {
    if sim.n_rows() != real.n_rows() {
        return Err(Error::InvalidArgument(format!(
            "simulated data has {} rows but the real data {}",
            sim.n_rows(),
            real.n_rows()
        )));
    }
    let mask = NaMask::new(real);
    if mask.is_empty() {
        return Ok(());
    }
    let n_real = mask.offsets.len() - 1;
    let k = mask.offsets[1] - mask.offsets[0];
    let equal = (0..n_real).all(|j| mask.offsets[j + 1] - mask.offsets[j] == k);
    if equal && k > 1 {
        // flat vector of length k * n_real, recycled and cut to ncol(sim)
        for j in 0..sim.n_cols() {
            let r = mask.rows[j % mask.rows.len()] as usize;
            if let Some(v) = sim.col_mut(j).get_mut(r) {
                *v = NA;
            }
        }
        Ok(())
    } else {
        apply_na_mask(sim, real, 0)
    }
}

/// Apply the driver's NA masking to a simulated matrix (see [`NaMask`]).
/// `first_locus` is the index of the first column of `sim` within the full
/// simulation (0 unless `sim` is a chunk).
pub fn apply_na_mask(sim: &mut SnpMatrix, real: &SnpMatrix, first_locus: usize) -> Result<()> {
    if sim.n_rows() != real.n_rows() {
        return Err(Error::InvalidArgument(format!(
            "simulated data has {} rows but the real data {}",
            sim.n_rows(),
            real.n_rows()
        )));
    }
    let mask = NaMask::new(real);
    if mask.is_empty() {
        return Ok(());
    }
    for j in 0..sim.n_cols() {
        mask.apply_to_col(sim.col_mut(j), first_locus + j);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::native_rng::{stream, uniform};
    use crate::newick::parse;
    use rand::RngExt;
    use rand_distr::{Distribution, Poisson};

    /// Build a random rooted tree with `n_tips` tips and optional polytomies
    /// (up to `max_children` per internal node) and zero-length edges.
    fn random_tree(seed: u64, n_tips: usize, max_children: usize, zero_prob: f64) -> Tree {
        let mut rng = stream(seed, 99, n_tips as u64, max_children as u64);
        // Start from individual tip clades and repeatedly merge 2..=max_children
        // clades into a new internal node until a single root remains.
        let mut active: Vec<u32> = (0..n_tips as u32).collect();
        let mut raw_edges: Vec<(u32, u32, f64)> = Vec::new();
        let mut next_internal = n_tips as u32;
        while active.len() > 1 {
            let max_k = max_children.min(active.len());
            let k = if max_k <= 2 {
                2
            } else {
                2 + (rng.random::<u32>() as usize) % (max_k - 1)
            };
            let parent = next_internal;
            next_internal += 1;
            for _ in 0..k {
                let idx = (rng.random::<u32>() as usize) % active.len();
                let child = active.swap_remove(idx);
                let len = if uniform(&mut rng) < zero_prob {
                    0.0
                } else {
                    0.05 + uniform(&mut rng) * 2.0
                };
                raw_edges.push((parent, child, len));
            }
            active.push(parent);
        }
        // Renumber internal nodes so that the root (`active[0]`) is `n_tips`.
        let old_root = active[0];
        let n_node = (next_internal as usize) - n_tips;
        let mut map: Vec<u32> = vec![0; n_tips + n_node];
        for (i, slot) in map.iter_mut().enumerate().take(n_tips) {
            *slot = i as u32;
        }
        map[old_root as usize] = n_tips as u32;
        let mut cur = (n_tips + 1) as u32;
        for v in (n_tips as u32)..next_internal {
            if v != old_root {
                map[v as usize] = cur;
                cur += 1;
            }
        }
        let mut edge = Vec::with_capacity(raw_edges.len());
        let mut edge_length = Vec::with_capacity(raw_edges.len());
        for (p, c, l) in raw_edges {
            edge.push([map[p as usize], map[c as usize]]);
            edge_length.push(l);
        }
        // Ensure at least one positive-length edge.
        if edge_length.iter().all(|&l| l == 0.0) {
            edge_length[0] = 1.0;
        }
        let tips: Vec<String> = (0..n_tips).map(|i| format!("t{i}")).collect();
        let mut t = Tree::new(
            n_tips,
            edge,
            edge_length,
            tips,
            None,
            None,
            Order::Unspecified,
        )
        .unwrap();
        t.reorder(Order::Pruningwise).unwrap();
        t
    }

    fn prop_tip_sum(
        prop: &[(u32, u32, u32)],
        hits: &[u32],
        root: u8,
        n_tips: usize,
        n_nodes: usize,
        n_edges: usize,
    ) -> usize {
        let mut node = vec![root; n_nodes];
        let mut flip = vec![0u8; n_edges];
        for &e in hits {
            flip[e as usize] ^= 1;
        }
        for &(p, c, e) in prop {
            node[c as usize] = node[p as usize] ^ flip[e as usize];
        }
        node[..n_tips].iter().map(|&v| v as usize).sum()
    }

    /// Reference implementation of `NullSimulation::plan_native` using the
    /// original per-attempt full-tree propagation.
    fn plan_native_propagation_ref(
        tree: &Tree,
        n_snps: usize,
        n_subs: &NSubs,
        seed: u64,
        opts: &SimOptions,
    ) -> Result<NullSimulation> {
        let mut tree = tree.clone();
        tree.reorder(Order::Pruningwise)?;
        let n_tips = tree.n_tips;
        let n_edges = tree.n_edges();
        let n_nodes = tree.n_nodes();
        validate_poly_threshold(opts.poly_threshold)?;
        let positive: Vec<f64> = tree.edge_length.clone();
        let n_positive = positive.iter().filter(|&&w| w > 0.0).count();
        let mut n_mts = vec![0u32; n_snps];
        match n_subs {
            NSubs::Poisson(mu) => {
                let pois = Poisson::new(*mu).unwrap();
                for (l, m) in n_mts.iter_mut().enumerate() {
                    let mut rng = stream(seed, 3, l as u64, 0);
                    loop {
                        let v = pois.sample(&mut rng);
                        if v >= 1.0 {
                            *m = v as u32;
                            break;
                        }
                    }
                }
            }
            dist @ NSubs::Distribution { .. } => {
                let dp = dist_prop(&dist.dense()?, n_snps)?;
                let mut perm: Vec<u32> = (0..n_snps as u32).collect();
                let mut rng = stream(seed, 2, 0, 0);
                for i in (1..perm.len()).rev() {
                    let j = (uniform(&mut rng) * (i + 1) as f64) as usize;
                    perm.swap(i, j.min(i));
                }
                let mut pos = 0usize;
                for (j, &cnt) in dp.iter().enumerate() {
                    for &l in &perm[pos..pos + cnt] {
                        n_mts[l as usize] = (j + 1) as u32;
                    }
                    pos += cnt;
                }
            }
        }
        let order = tree.edges_top_down();
        let prop: Vec<(u32, u32, u32)> = order
            .iter()
            .map(|&e| (tree.edge[e as usize][0], tree.edge[e as usize][1], e))
            .collect();
        let wi = rand::distr::weighted::WeightedIndex::new(&positive).unwrap();
        let pos_edges: Vec<u32> = (0..n_edges as u32)
            .filter(|&e| positive[e as usize] > 0.0)
            .collect();
        let n_min = min_minor_count(n_tips, opts.poly_threshold);
        let max_attempts = opts.max_redraw_iterations.max(1);
        let mut root_vec = Vec::with_capacity(n_snps);
        let mut offsets = Vec::with_capacity(n_snps + 1);
        let mut edges = Vec::new();
        offsets.push(0);
        let mut node = vec![0u8; n_nodes];
        let mut flip = vec![0u8; n_edges];
        for (l, &m) in n_mts.iter().enumerate() {
            let k = m as usize;
            let root = u8::from(uniform(&mut stream(seed, 0, l as u64, 0)) < 0.5);
            let mut hits: Vec<u32> = Vec::with_capacity(k);
            let mut ok = false;
            for attempt in 0..max_attempts as u64 {
                let mut rng = stream(seed, 1, l as u64, attempt);
                hits.clear();
                if k > n_edges {
                    for _ in 0..k {
                        hits.push(wi.sample(&mut rng) as u32);
                    }
                } else if k > n_positive {
                    return Err(Error::InvalidArgument("too few positive edges".into()));
                } else if k * 4 <= n_positive {
                    while hits.len() < k {
                        let e = wi.sample(&mut rng) as u32;
                        if !hits.contains(&e) {
                            hits.push(e);
                        }
                    }
                } else {
                    let mut keys: Vec<(f64, u32)> = pos_edges
                        .iter()
                        .map(|&e| {
                            let u = uniform(&mut rng).max(f64::MIN_POSITIVE);
                            (-u.ln() / positive[e as usize], e)
                        })
                        .collect();
                    keys.sort_by(|a, b| a.0.total_cmp(&b.0));
                    hits.extend(keys[..k].iter().map(|x| x.1));
                }
                hits.sort_unstable();
                node.fill(root);
                for &e in &hits {
                    flip[e as usize] ^= 1;
                }
                for &(p, c, e) in &prop {
                    node[c as usize] = node[p as usize] ^ flip[e as usize];
                }
                for &e in &hits {
                    flip[e as usize] = 0;
                }
                let csum: usize = node[..n_tips].iter().map(|&v| v as usize).sum();
                if !is_monomorphic(csum, n_tips, n_min) {
                    root_vec.push(root);
                    edges.extend_from_slice(&hits);
                    offsets.push(edges.len());
                    ok = true;
                    break;
                }
            }
            assert!(ok);
        }
        Ok(NullSimulation {
            n_tips,
            n_nodes,
            n_edges,
            n_snps,
            tip_label: tree.tip_label.clone(),
            root: root_vec,
            n_mts,
            offsets,
            edges,
            prop,
            redraws: Vec::new(),
        })
    }

    #[test]
    fn edge_intervals_match_full_propagation_on_random_trees() {
        let mut trees = vec![
            random_tree(1, 5, 2, 0.0),
            random_tree(2, 20, 2, 0.0),
            random_tree(3, 35, 5, 0.0),  // polytomies
            random_tree(4, 50, 4, 0.25), // polytomies + zero-length edges
            random_tree(5, 100, 2, 0.1), // larger binary tree
            // Midpoint-rooted unrooted tree whose parent ids do NOT precede children
            parse("(a:1,b:1,((c:1,d:3):1,(e:1,f:2):1):1);")
                .unwrap()
                .prepare_like_treewas()
                .unwrap(),
            // Star tree (single internal node polytomy)
            parse("(a:1,b:1,c:1,d:1,e:1,f:1);").unwrap(),
        ];
        for t in &mut trees {
            t.reorder(Order::Pruningwise).unwrap();
        }
        let mut ep = Vec::new();
        for (ti, tree) in trees.iter().enumerate() {
            let n_tips = tree.n_tips;
            let n_nodes = tree.n_nodes();
            let n_edges = tree.n_edges();
            let prop: Vec<(u32, u32, u32)> = tree
                .edges_top_down()
                .into_iter()
                .map(|e| (tree.edge[e as usize][0], tree.edge[e as usize][1], e))
                .collect();
            let iv = EdgeIntervals::from_tree(tree);
            let mut rng = stream(777, ti as u64, 0, 0);

            // Empty hits and single-edge hits (every edge)
            for root in [0u8, 1u8] {
                assert_eq!(
                    iv.tip_sum(&[], root, n_tips, &mut ep),
                    prop_tip_sum(&prop, &[], root, n_tips, n_nodes, n_edges)
                );
                for e in 0..n_edges as u32 {
                    // 1x, 2x (cancel), 3x (keep) identical hits
                    for mult in 1..=3 {
                        let hits = vec![e; mult];
                        assert_eq!(
                            iv.tip_sum(&hits, root, n_tips, &mut ep),
                            prop_tip_sum(&prop, &hits, root, n_tips, n_nodes, n_edges),
                            "tree {ti} edge {e} mult {mult} root {root}"
                        );
                    }
                }
            }

            // Random hit sets of varying sizes, including duplicates and k > n_edges
            for &k in &[1usize, 2, 3, 4, 7, 15, n_edges, n_edges + 5] {
                for trial in 0..25 {
                    let mut hits = Vec::with_capacity(k);
                    for _ in 0..k {
                        hits.push((rng.random::<u32>() as usize % n_edges) as u32);
                    }
                    let root = (trial & 1) as u8;
                    let fast = iv.tip_sum(&hits, root, n_tips, &mut ep);
                    let slow = prop_tip_sum(&prop, &hits, root, n_tips, n_nodes, n_edges);
                    assert_eq!(fast, slow, "tree {ti} k={k} trial={trial} hits={hits:?}");
                }
            }
        }
    }

    #[test]
    fn plan_native_is_bit_identical_to_propagation_reference() {
        let mid = parse("(a:1,b:1,((c:1,d:3):1,(e:1,f:2):1):1);")
            .unwrap()
            .prepare_like_treewas()
            .unwrap();
        let trees = [
            random_tree(10, 30, 2, 0.0),
            random_tree(11, 25, 5, 0.0),  // polytomies
            random_tree(12, 20, 3, 0.25), // zero-length edges + polytomies
            mid,
        ];
        for (ti, tree) in trees.iter().enumerate() {
            let n_edges = tree.n_edges();
            // Mix small k (rejection branch), large k (Efraimidis-Spirakis branch),
            // and k > n_edges (with-replacement branch with duplicate hits).
            let n_pos = tree.edge_length.iter().filter(|&&w| w > 0.0).count();
            let mut counts = vec![0.0; n_edges + 3];
            counts[0] = 40.0; // k = 1
            counts[1] = 25.0; // k = 2
            if n_pos >= 4 {
                let ef_k = (n_pos / 2).max(1);
                counts[ef_k - 1] = 15.0; // triggers Efraimidis-Spirakis
            }
            counts[n_edges + 2] = 10.0; // k = n_edges + 3 > n_edges (with replacement)

            let cases = [
                (NSubs::from_counts(counts), 0.01),
                (NSubs::from_counts(vec![50.0, 20.0, 10.0]), 0.15),
                (NSubs::from_counts(vec![50.0, 20.0]), 0.0),
                (NSubs::Poisson(2.5), 0.05),
            ];
            for (ci, (ns, poly)) in cases.iter().enumerate() {
                let opts = SimOptions {
                    poly_threshold: *poly,
                    ..SimOptions::default()
                };
                let seed = 1000 + (ti * 10 + ci) as u64;
                let fast = NullSimulation::plan_native(tree, 80, ns, seed, &opts).unwrap();
                let slow = plan_native_propagation_ref(tree, 80, ns, seed, &opts).unwrap();
                assert_eq!(fast.root(), slow.root(), "tree {ti} case {ci}: root");
                assert_eq!(fast.n_mts(), slow.n_mts(), "tree {ti} case {ci}: n_mts");
                for l in 0..fast.n_snps() {
                    assert_eq!(
                        fast.edges(l),
                        slow.edges(l),
                        "tree {ti} case {ci} locus {l}: edges"
                    );
                }
                assert_eq!(
                    fast.to_matrix(None).unwrap(),
                    slow.to_matrix(None).unwrap(),
                    "tree {ti} case {ci}: matrix"
                );
            }
        }
    }

    #[test]
    fn poly_threshold_validation_and_zero_requires_polymorphism() {
        let tree = random_tree(42, 20, 2, 0.0);
        let ns = NSubs::from_counts(vec![10.0, 5.0]);
        for bad in [
            -0.01,
            -1.0,
            0.5,
            0.6,
            1.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let opts = SimOptions {
                poly_threshold: bad,
                ..SimOptions::default()
            };
            assert!(
                NullSimulation::plan_native(&tree, 10, &ns, 1, &opts).is_err(),
                "plan_native should reject poly_threshold={bad}"
            );
            assert!(
                NullSimulation::plan(&tree, 10, &ns, Some(1), &opts).is_err(),
                "plan should reject poly_threshold={bad}"
            );
        }
        // poly_threshold == 0.0: still rejects monomorphic loci (minimum 1 tip of each allele),
        // even with with-replacement sampling where duplicate edges can cancel out.
        let mut counts = vec![0.0; tree.n_edges() + 2];
        counts[0] = 20.0;
        counts[tree.n_edges() + 1] = 20.0;
        let opts = SimOptions {
            poly_threshold: 0.0,
            ..SimOptions::default()
        };
        let sim =
            NullSimulation::plan_native(&tree, 40, &NSubs::from_counts(counts), 7, &opts).unwrap();
        let mut ws = sim.workspace();
        for l in 0..sim.n_snps() {
            let s = sim.tip_sum(l, &mut ws);
            assert!(s >= 1 && s < tree.n_tips, "locus {l} monomorphic: sum={s}");
        }
        // Valid poly_threshold that cannot be satisfied on a 10-tip star tree with k = 1
        // must hit max_redraw_iterations cleanly.
        let star = parse("(t0:1,t1:1,t2:1,t3:1,t4:1,t5:1,t6:1,t7:1,t8:1,t9:1);").unwrap();
        let impossible = SimOptions {
            poly_threshold: 0.3, // needs >= 3 tips, k=1 can only give 1 tip
            max_redraw_iterations: 5,
            ..SimOptions::default()
        };
        let err_nat =
            NullSimulation::plan_native(&star, 5, &NSubs::from_counts(vec![1.0]), 1, &impossible)
                .unwrap_err()
                .to_string();
        assert!(err_nat.contains("5 redraw"), "{err_nat}");
        let err_r = NullSimulation::plan(
            &star,
            5,
            &NSubs::from_counts(vec![1.0]),
            Some(1),
            &impossible,
        )
        .unwrap_err()
        .to_string();
        assert!(err_r.contains("5 redraw"), "{err_r}");
    }
}
