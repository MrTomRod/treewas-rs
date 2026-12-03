//! Association scores: terminal (score 1), simultaneous (score 2) and
//! subsequent (score 3).
//!
//! Ports of `terminal.test.R`, `simultaneous.test.R`, `subsequent.test.R`
//! (including `get.score3` with `l = NULL`) and of the dispatch
//! `assoc.test` / `get.assoc.scores` in `get.sig.snps.R`.  The `"cor"` and
//! `"fisher"` tests are out of scope.
//!
//! # Design
//!
//! Every score is a per-locus reduction over *units* (individuals for the
//! terminal test, tree edges for simultaneous/subsequent, nodes for the
//! `correct.prop`/categorical subsequent variants).  Everything that does not
//! depend on the locus (rescaled phenotype, per-edge phenotype differences,
//! per-unit term tables, category codes) is precomputed once in a
//! [`ScoreContext`]; scoring a locus is then allocation-free
//! ([`ScoreContext::score`] with a reusable [`Workspace`]), which is what the
//! null simulation needs (10x the loci, scored one at a time).
//!
//! For genotypes coded `0/1/NA` (`u8`, [`crate::data::NA`] = 2) the term of
//! a unit depends only on the (one or two) binary states involved, so the
//! context stores a 2-entry (terminal) or 4-entry (edge) table of terms per
//! unit, evaluated with *exactly* R's floating-point expression; a locus is
//! then a sum of table lookups.  Fractional / arbitrary genotype states
//! (`f64`, `NaN` = `NA`) are scored by [`ScoreContext::score_f64`], which
//! evaluates the same expression directly.
//!
//! # Numerical agreement with R
//!
//! R's `colSums()` accumulates in x87 `long double`.  With
//! [`SumMode::R80`] this is emulated bit-exactly; the default
//! [`SumMode::Fast`] uses a correctly-rounding double-double accumulator,
//! which is **bit-identical to R whenever the sums are exact in 80 bits**
//! (all terms integer valued, i.e. binary phenotypes - this case is detected
//! and uses plain `f64` addition) and otherwise within 1 ulp of R.
//! Row/edge order of the summation is R's (`tree$edge` rows of the
//! pruningwise tree; individuals in row order).
//!
//! # Degenerate chi-square tables (categorical tests)
//!
//! R's `chisq.test(x, y)` stops with `'x' and 'y' must have at least 2
//! levels` when a locus is monomorphic among the individuals considered (or
//! the phenotype has a single level) - inside `sapply`, so the *whole*
//! `treeWAS()` run aborts (verified, see `_components/quirks.json`).
//! Default here (**documented deviation**): such a locus scores `0` (no
//! association; it then flows through quantile/ecdf like any other value).
//! [`ScoreOptions::strict_r`] makes the matrix drivers return an error like
//! R.
//!
//! # `correct.prop = TRUE` 0/0
//!
//! The marginal-corrected score divides by
//! `sqrt(n0 * n1 * sum(1-P) * sum(P))`; for a locus with `n0 = 0` or
//! `n1 = 0` (or constant phenotype) this is `0/0 = NaN` (or `+-Inf`) in R
//! and is replicated.  See [`crate::significance`] for what happens to `NaN`
//! scores downstream.

use crate::data::SnpMatrix;
use crate::error::{Error, Result};
use crate::rstats::{
    Accumulator, DdSum, LongDouble, SumMode, chisq_from_counts_with, rescale01, sum_na_rm,
};
use crate::tree::{Order, Tree};
use rayon::prelude::*;

/// Which association score.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Test {
    /// Score 1 (`terminal.test`): tip genotype vs tip phenotype.
    Terminal,
    /// Score 2 (`simultaneous.test`): changes along branches.
    Simultaneous,
    /// Score 3 (`subsequent.test`): integral-based score along branches.
    Subsequent,
}

impl Test {
    /// R's name for the test (`"terminal"`, `"simultaneous"`, `"subsequent"`).
    pub fn name(self) -> &'static str {
        match self {
            Test::Terminal => "terminal",
            Test::Simultaneous => "simultaneous",
            Test::Subsequent => "subsequent",
        }
    }

    /// `true` for the tests that use the ancestral reconstruction of all
    /// nodes (simultaneous, subsequent).
    pub fn uses_reconstruction(self) -> bool {
        !matches!(self, Test::Terminal)
    }

    /// All three tests in treeWAS order.
    pub const ALL: [Test; 3] = [Test::Terminal, Test::Simultaneous, Test::Subsequent];
}

/// Options of the score computations.
#[derive(Clone, Copy, Debug)]
pub struct ScoreOptions {
    /// `correct.prop`: marginal-corrected (phi) variant of scores 1 and 3
    /// (ignored for score 2 and for categorical phenotypes, as in R).
    pub correct_prop: bool,
    /// `categorical`: chi-square based scores (sum of pairwise `abs` scores
    /// for score 2).
    pub categorical: bool,
    /// Accumulator emulating `colSums`; see the module documentation.
    pub sum_mode: SumMode,
    /// Mirror R's error on degenerate chi-square tables instead of scoring
    /// them `0` (see module docs).  Only checked by the matrix drivers.
    pub strict_r: bool,
}

impl Default for ScoreOptions {
    fn default() -> Self {
        ScoreOptions {
            correct_prop: false,
            categorical: false,
            sum_mode: SumMode::Fast,
            strict_r: false,
        }
    }
}

/// Tree edges in the order R's association tests use: `tree$edge` of
/// `reorder.phylo(tree, "pruningwise")`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Edges {
    parent: Vec<u32>,
    child: Vec<u32>,
    n_nodes: usize,
}

impl Edges {
    /// Edges of `tree` after `reorder.phylo(tree, "pruningwise")`.
    pub fn from_tree(tree: &Tree) -> Result<Edges> {
        let mut t = tree.clone();
        t.reorder(Order::Pruningwise)?;
        Edges::from_rows(&t.edge, t.n_tips + t.n_node)
    }

    /// Edges given as `[parent, child]` rows (0-based node ids) in the exact
    /// order to be used; ids must be `< n_nodes`.
    pub fn from_rows(rows: &[[u32; 2]], n_nodes: usize) -> Result<Edges> {
        if rows
            .iter()
            .any(|r| r[0] as usize >= n_nodes || r[1] as usize >= n_nodes)
        {
            return Err(Error::InvalidTree(
                "edge refers to a node id >= n_nodes".into(),
            ));
        }
        Ok(Edges {
            parent: rows.iter().map(|r| r[0]).collect(),
            child: rows.iter().map(|r| r[1]).collect(),
            n_nodes,
        })
    }

    /// Number of edges.
    pub fn len(&self) -> usize {
        self.parent.len()
    }

    /// `true` if there are no edges.
    pub fn is_empty(&self) -> bool {
        self.parent.is_empty()
    }

    /// Number of nodes (tips + internal).
    pub fn n_nodes(&self) -> usize {
        self.n_nodes
    }
}

/// Plain `f64` accumulation; exact when all terms are small integers.
#[derive(Clone, Copy)]
struct PlainSum(f64);

impl Accumulator for PlainSum {
    #[inline]
    fn zero() -> Self {
        PlainSum(0.0)
    }
    #[inline]
    fn add(&mut self, x: f64) {
        self.0 += x;
    }
    #[inline]
    fn value(&self) -> f64 {
        self.0
    }
}

/// Reusable scratch space for [`ScoreContext::score`]; create with
/// [`ScoreContext::workspace`] (one per thread).
#[derive(Clone, Debug, Default)]
pub struct Workspace {
    counts: Vec<u32>,
    sums: Vec<f64>,
}

const CAT_NA: u32 = u32::MAX;

#[derive(Clone, Debug)]
enum Kind {
    /// Terminal default: per-individual rescaled phenotype and term table.
    Terminal {
        p: Vec<f64>,
        tab: Vec<[f64; 2]>,
        denom: f64,
    },
    /// Simultaneous default: per-edge phenotype differences.
    Simultaneous {
        pdiff: Vec<f64>,
        tab: Vec<[f64; 4]>,
        edges: Edges,
    },
    /// Subsequent default (`get.score3`, `l = NULL`).
    Subsequent {
        pa: Vec<f64>,
        pd: Vec<f64>,
        tab: Vec<[f64; 4]>,
        edges: Edges,
        ne: f64,
    },
    /// Marginal-corrected phi over `n` units (terminal tips / all nodes).
    Phi {
        p: Vec<f64>,
        tab: Vec<[[f64; 4]; 2]>,
        sum_1mp: f64,
        sum_p: f64,
    },
    /// Categorical chi-square over `n` units (terminal tips / all nodes).
    Chisq { codes: Vec<u32>, k: usize },
    /// Categorical simultaneous: per edge, per level pair, the 0/1 phenotype
    /// difference.
    SimCat {
        pd: Vec<f64>,
        np: usize,
        edges: Edges,
    },
}

/// Everything about a phenotype/tree that does not depend on the locus,
/// ready to score single loci ([`score`](Self::score)) or whole matrices.
#[derive(Clone, Debug)]
pub struct ScoreContext {
    test: Test,
    opts: ScoreOptions,
    n_rows: usize,
    kind: Kind,
    /// All table terms are small integers: plain `f64` summation is exact.
    int_exact: bool,
}

#[inline]
fn term1(pd: f64, s: f64) -> f64 {
    // (Pd*Sd - (1 - Pd)*Sd - Pd*(1 - Sd) + (1 - Pd)*(1 - Sd))
    pd * s - (1.0 - pd) * s - pd * (1.0 - s) + (1.0 - pd) * (1.0 - s)
}

#[inline]
fn score3_term(pa: f64, pd: f64, sa: f64, sd: f64, n: f64) -> f64 {
    // get.score3(l = NULL): (4/3 Pa Sa + 2/3 Pa Sd + 2/3 Pd Sa + 4/3 Pd Sd - Pa - Pd - Sa - Sd + 1) / length(Pa)
    ((4.0 / 3.0) * pa * sa + (2.0 / 3.0) * pa * sd + (2.0 / 3.0) * pd * sa + (4.0 / 3.0) * pd * sd
        - pa
        - pd
        - sa
        - sd
        + 1.0)
        / n
}

#[inline]
fn phi_terms(p: f64, s: f64) -> [f64; 4] {
    // colSums arguments of the marginal-corrected score, in the order
    // (1-P)(1-S), P*S, (1-P)*S, P*(1-S)
    [(1.0 - p) * (1.0 - s), p * s, (1.0 - p) * s, p * (1.0 - s)]
}

fn all_small_ints<'a>(it: impl Iterator<Item = &'a f64>) -> bool {
    let mut n = 0usize;
    for &v in it {
        if v.is_nan() {
            continue;
        }
        if v.fract() != 0.0 || v.abs() > 1e6 {
            return false;
        }
        n += 1;
    }
    // partial sums stay far below 2^53 for n <= 2^30 terms of size <= 1e6
    n < (1 << 30)
}

fn categorical_codes(phen: &[f64]) -> (Vec<u32>, usize) {
    let mut lv: Vec<f64> = phen.iter().copied().filter(|v| !v.is_nan()).collect();
    lv.sort_unstable_by(|a, b| a.total_cmp(b));
    lv.dedup();
    let codes = phen
        .iter()
        .map(|&v| {
            if v.is_nan() {
                CAT_NA
            } else {
                lv.partition_point(|&l| l < v) as u32
            }
        })
        .collect();
    (codes, lv.len())
}

impl ScoreContext {
    /// Build the context for `test`.
    ///
    /// * `phen` - phenotype at the tips (terminal) or at all nodes
    ///   (simultaneous, subsequent; node ids as in the tree), `NaN` = `NA`,
    ///   numeric codes for categorical phenotypes.
    /// * `edges` - required for simultaneous and for non-`correct_prop`,
    ///   non-categorical subsequent.
    pub fn new(
        test: Test,
        phen: &[f64],
        edges: Option<&Edges>,
        opts: ScoreOptions,
    ) -> Result<ScoreContext> {
        let need_edges = |e: Option<&Edges>| -> Result<Edges> {
            let e = e.ok_or_else(|| {
                Error::InvalidArgument(format!("the {} test needs the tree edges", test.name()))
            })?;
            if e.n_nodes != phen.len() {
                return Err(Error::InvalidData(format!(
                    "phenotype reconstruction has {} entries but the tree has {} nodes",
                    phen.len(),
                    e.n_nodes
                )));
            }
            Ok(e.clone())
        };
        let n = phen.len();
        let mut int_exact = false;
        let kind = match test {
            Test::Terminal | Test::Subsequent if opts.categorical => {
                let (codes, k) = categorical_codes(phen);
                if test == Test::Subsequent {
                    // sanity: reconstruction must cover whole tree if given
                    if let Some(e) = edges {
                        need_edges(Some(e))?;
                    }
                }
                Kind::Chisq { codes, k }
            }
            Test::Terminal | Test::Subsequent if opts.correct_prop => {
                let p = rescale01(phen);
                let tab: Vec<[[f64; 4]; 2]> = p
                    .iter()
                    .map(|&pp| [phi_terms(pp, 0.0), phi_terms(pp, 1.0)])
                    .collect();
                let sum_1mp = sum_na_rm::<LongDouble>(p.iter().map(|&v| 1.0 - v));
                let sum_p = sum_na_rm::<LongDouble>(p.iter().copied());
                if let (Test::Subsequent, Some(e)) = (test, edges) {
                    need_edges(Some(e))?;
                }
                Kind::Phi {
                    p,
                    tab,
                    sum_1mp,
                    sum_p,
                }
            }
            Test::Terminal => {
                let p = rescale01(phen);
                let tab: Vec<[f64; 2]> = p
                    .iter()
                    .map(|&pp| [term1(pp, 0.0), term1(pp, 1.0)])
                    .collect();
                int_exact = all_small_ints(tab.iter().flatten());
                Kind::Terminal {
                    p,
                    tab,
                    denom: n as f64,
                }
            }
            Test::Simultaneous if opts.categorical => {
                let e = need_edges(edges)?;
                let mut lv: Vec<f64> = phen.iter().copied().filter(|v| !v.is_nan()).collect();
                lv.sort_unstable_by(|a, b| a.total_cmp(b));
                lv.dedup();
                if lv.len() < 2 {
                    return Err(Error::InvalidData(
                        "categorical simultaneous test needs at least two phenotype levels".into(),
                    ));
                }
                let mut pairs = Vec::new();
                for a in 0..lv.len() {
                    for b in a + 1..lv.len() {
                        pairs.push((lv[a], lv[b]));
                    }
                }
                let np = pairs.len();
                let mut pd = vec![f64::NAN; e.len() * np];
                for (q, &(la, lb)) in pairs.iter().enumerate() {
                    // pr: 1 for level la, 0 for level lb, NA otherwise
                    let pr: Vec<f64> = phen
                        .iter()
                        .map(|&v| {
                            if v == la {
                                1.0
                            } else if v == lb {
                                0.0
                            } else {
                                f64::NAN
                            }
                        })
                        .collect();
                    for (i, (&a, &c)) in e.parent.iter().zip(&e.child).enumerate() {
                        pd[i * np + q] = pr[a as usize] - pr[c as usize];
                    }
                }
                Kind::SimCat { pd, np, edges: e }
            }
            Test::Simultaneous => {
                let e = need_edges(edges)?;
                let p = rescale01(phen);
                let pdiff: Vec<f64> = e
                    .parent
                    .iter()
                    .zip(&e.child)
                    .map(|(&a, &c)| p[a as usize] - p[c as usize])
                    .collect();
                let tab: Vec<[f64; 4]> = pdiff
                    .iter()
                    .map(|&d| {
                        // (Sa - Sd) * (Pa - Pd) for (Sa, Sd) = (0,0), (0,1), (1,0), (1,1)
                        let t = |sa: f64, sd: f64| (sa - sd) * d;
                        [t(0.0, 0.0), t(0.0, 1.0), t(1.0, 0.0), t(1.0, 1.0)]
                    })
                    .collect();
                int_exact = all_small_ints(tab.iter().flatten());
                Kind::Simultaneous {
                    pdiff,
                    tab,
                    edges: e,
                }
            }
            Test::Subsequent => {
                let e = need_edges(edges)?;
                let p = rescale01(phen);
                let pa: Vec<f64> = e.parent.iter().map(|&a| p[a as usize]).collect();
                let pd: Vec<f64> = e.child.iter().map(|&c| p[c as usize]).collect();
                let ne = e.len() as f64;
                let tab: Vec<[f64; 4]> = pa
                    .iter()
                    .zip(&pd)
                    .map(|(&a, &d)| {
                        [
                            score3_term(a, d, 0.0, 0.0, ne),
                            score3_term(a, d, 0.0, 1.0, ne),
                            score3_term(a, d, 1.0, 0.0, ne),
                            score3_term(a, d, 1.0, 1.0, ne),
                        ]
                    })
                    .collect();
                Kind::Subsequent {
                    pa,
                    pd,
                    tab,
                    edges: e,
                    ne,
                }
            }
        };
        Ok(ScoreContext {
            test,
            opts,
            n_rows: n,
            kind,
            int_exact,
        })
    }

    /// Number of rows each genotype column must have (tips for the terminal
    /// test, all nodes otherwise).
    pub fn n_rows(&self) -> usize {
        self.n_rows
    }

    /// The test this context scores.
    pub fn test(&self) -> Test {
        self.test
    }

    /// The options in force.
    pub fn options(&self) -> &ScoreOptions {
        &self.opts
    }

    /// Fresh scratch space (one per thread).
    pub fn workspace(&self) -> Workspace {
        let mut w = Workspace::default();
        match &self.kind {
            Kind::Chisq { k, .. } => w.counts = vec![0; 2 * k],
            Kind::SimCat { np, .. } => w.sums = vec![0.0; *np],
            _ => {}
        }
        w
    }

    /// Score one locus given as `0/1/NA` (`NA` = 2) states of all
    /// `n_rows()` units.  Returns `NaN` if `col.len() != n_rows()`.
    ///
    /// The score is signed; significance testing uses `abs`.
    pub fn score(&self, col: &[u8], ws: &mut Workspace) -> f64 {
        if col.len() != self.n_rows {
            return f64::NAN;
        }
        if self.int_exact {
            return self.score_u8::<PlainSum>(col, ws);
        }
        match self.opts.sum_mode {
            SumMode::Fast => self.score_u8::<DdSum>(col, ws),
            SumMode::R80 => self.score_u8::<LongDouble>(col, ws),
        }
    }

    fn score_u8<A: Accumulator>(&self, col: &[u8], ws: &mut Workspace) -> f64 {
        match &self.kind {
            Kind::Terminal { tab, denom, .. } => {
                let mut a = A::zero();
                for (&s, t) in col.iter().zip(tab) {
                    if s < 2 {
                        let v = t[s as usize];
                        if !v.is_nan() {
                            a.add(v);
                        }
                    }
                }
                a.value() / denom
            }
            Kind::Simultaneous { tab, edges, .. } => {
                let mut a = A::zero();
                for ((&p, &c), t) in edges.parent.iter().zip(&edges.child).zip(tab) {
                    let (sa, sd) = (col[p as usize], col[c as usize]);
                    if sa < 2 && sd < 2 {
                        let v = t[(sa * 2 + sd) as usize];
                        if !v.is_nan() {
                            a.add(v);
                        }
                    }
                }
                a.value()
            }
            Kind::Subsequent { tab, edges, .. } => {
                let mut a = A::zero();
                for ((&p, &c), t) in edges.parent.iter().zip(&edges.child).zip(tab) {
                    let (sa, sd) = (col[p as usize], col[c as usize]);
                    if sa < 2 && sd < 2 {
                        let v = t[(sa * 2 + sd) as usize];
                        if !v.is_nan() {
                            a.add(v);
                        }
                    }
                }
                a.value()
            }
            Kind::Phi {
                tab,
                sum_1mp,
                sum_p,
                ..
            } => {
                let mut acc = [A::zero(); 4];
                let (mut n0, mut n1) = (0u32, 0u32);
                for (&s, t) in col.iter().zip(tab) {
                    if s < 2 {
                        if s == 0 {
                            n0 += 1;
                        } else {
                            n1 += 1;
                        }
                        let tv = &t[s as usize];
                        for q in 0..4 {
                            if !tv[q].is_nan() {
                                acc[q].add(tv[q]);
                            }
                        }
                    }
                }
                phi_combine(
                    acc[0].value(),
                    acc[1].value(),
                    acc[2].value(),
                    acc[3].value(),
                    n0 as f64,
                    n1 as f64,
                    *sum_1mp,
                    *sum_p,
                )
            }
            Kind::Chisq { codes, k } => {
                let k = *k;
                ws.counts.clear();
                ws.counts.resize(2 * k, 0);
                for (&s, &c) in col.iter().zip(codes) {
                    if s < 2 && c != CAT_NA {
                        ws.counts[s as usize * k + c as usize] += 1;
                    }
                }
                self.chisq_score::<A>(&ws.counts, k)
            }
            Kind::SimCat { pd, np, edges } => {
                let np = *np;
                ws.sums.clear();
                ws.sums.resize(np, 0.0);
                for (i, (&p, &c)) in edges.parent.iter().zip(&edges.child).enumerate() {
                    let (sa, sd) = (col[p as usize], col[c as usize]);
                    if sa < 2 && sd < 2 && sa != sd {
                        let d = if sa > sd { 1.0 } else { -1.0 };
                        let row = &pd[i * np..(i + 1) * np];
                        for (sum, &v) in ws.sums.iter_mut().zip(row) {
                            if !v.is_nan() {
                                *sum += d * v;
                            }
                        }
                    }
                }
                ws.sums.iter().map(|v| v.abs()).sum()
            }
        }
    }

    fn chisq_score<A: Accumulator>(&self, counts: &[u32], k: usize) -> f64 {
        match chisq_from_counts_with::<A>(counts, k, 2) {
            Some(stat) => (stat / self.n_rows as f64).sqrt(),
            None => {
                if self.opts.strict_r {
                    f64::NAN
                } else {
                    0.0
                }
            }
        }
    }

    /// Score one locus with arbitrary numeric states (`NaN` = `NA`), e.g.
    /// fractional reconstructed genotypes.  The score expressions are
    /// evaluated directly (no tables).  For categorical scores the genotype
    /// states are treated as factor levels.
    pub fn score_f64(&self, col: &[f64], ws: &mut Workspace) -> f64 {
        if col.len() != self.n_rows {
            return f64::NAN;
        }
        match self.opts.sum_mode {
            SumMode::Fast => self.score_f64_impl::<DdSum>(col, ws),
            SumMode::R80 => self.score_f64_impl::<LongDouble>(col, ws),
        }
    }

    fn score_f64_impl<A: Accumulator>(&self, col: &[f64], ws: &mut Workspace) -> f64 {
        match &self.kind {
            Kind::Terminal { p, denom, .. } => {
                let mut a = A::zero();
                for (&s, &pp) in col.iter().zip(p) {
                    let v = term1(pp, s);
                    if !v.is_nan() {
                        a.add(v);
                    }
                }
                a.value() / denom
            }
            Kind::Simultaneous { pdiff, edges, .. } => {
                let mut a = A::zero();
                for ((&p, &c), &pdv) in edges.parent.iter().zip(&edges.child).zip(pdiff) {
                    let v = (col[p as usize] - col[c as usize]) * pdv;
                    if !v.is_nan() {
                        a.add(v);
                    }
                }
                a.value()
            }
            Kind::Subsequent {
                pa, pd, edges, ne, ..
            } => {
                let mut a = A::zero();
                for (((&p, &c), &pav), &pdv) in
                    edges.parent.iter().zip(&edges.child).zip(pa).zip(pd)
                {
                    let v = score3_term(pav, pdv, col[p as usize], col[c as usize], *ne);
                    if !v.is_nan() {
                        a.add(v);
                    }
                }
                a.value()
            }
            Kind::Phi {
                p, sum_1mp, sum_p, ..
            } => {
                let mut acc = [A::zero(); 4];
                let (mut n0, mut n1) = (A::zero(), A::zero());
                for (&s, &pp) in col.iter().zip(p) {
                    if !s.is_nan() {
                        n0.add(1.0 - s);
                        n1.add(s);
                    }
                    let tv = phi_terms(pp, s);
                    for q in 0..4 {
                        if !tv[q].is_nan() {
                            acc[q].add(tv[q]);
                        }
                    }
                }
                phi_combine(
                    acc[0].value(),
                    acc[1].value(),
                    acc[2].value(),
                    acc[3].value(),
                    n0.value(),
                    n1.value(),
                    *sum_1mp,
                    *sum_p,
                )
            }
            Kind::Chisq { codes, k } => {
                // general factor levels of the genotype column
                let mut lv: Vec<f64> = col.iter().copied().filter(|v| !v.is_nan()).collect();
                lv.sort_unstable_by(|a, b| a.total_cmp(b));
                lv.dedup();
                let nc = lv.len().max(1);
                let mut counts = vec![0u32; k * nc];
                for (&s, &c) in col.iter().zip(codes) {
                    if !s.is_nan() && c != CAT_NA {
                        counts[lv.partition_point(|&l| l < s) * k + c as usize] += 1;
                    }
                }
                let _ = ws;
                match chisq_from_counts_with::<A>(&counts, *k, nc) {
                    Some(stat) => (stat / self.n_rows as f64).sqrt(),
                    None => {
                        if self.opts.strict_r {
                            f64::NAN
                        } else {
                            0.0
                        }
                    }
                }
            }
            Kind::SimCat { pd, np, edges } => {
                let np = *np;
                ws.sums.clear();
                ws.sums.resize(np, 0.0);
                for (i, (&p, &c)) in edges.parent.iter().zip(&edges.child).enumerate() {
                    let d = col[p as usize] - col[c as usize];
                    if d == 0.0 || d.is_nan() {
                        continue;
                    }
                    for (sum, &v) in ws.sums.iter_mut().zip(&pd[i * np..(i + 1) * np]) {
                        let t = d * v;
                        if !t.is_nan() {
                            *sum += t;
                        }
                    }
                }
                ws.sums.iter().map(|v| v.abs()).sum()
            }
        }
    }

    /// Score every locus (column) of `snps` in parallel.
    ///
    /// Errors if the number of rows is wrong, or - with
    /// [`ScoreOptions::strict_r`] - if a categorical locus is degenerate
    /// (R's "must have at least 2 levels" error).
    pub fn score_matrix(&self, snps: &SnpMatrix) -> Result<Vec<f64>> {
        if snps.n_rows() != self.n_rows {
            return Err(Error::InvalidData(format!(
                "{} test: genotype matrix has {} rows but {} are required",
                self.test.name(),
                snps.n_rows(),
                self.n_rows
            )));
        }
        let n = snps.n_rows();
        let data = snps.as_slice();
        let out: Vec<f64> = (0..snps.n_cols())
            .into_par_iter()
            .map_init(
                || self.workspace(),
                |ws, j| self.score(&data[j * n..(j + 1) * n], ws),
            )
            .collect();
        if self.opts.strict_r && self.opts.categorical && out.iter().any(|v| v.is_nan()) {
            return Err(Error::InvalidData(
                "chisq.test: 'x' and 'y' must have at least 2 levels (monomorphic locus)".into(),
            ));
        }
        Ok(out)
    }

    /// Like [`ScoreContext::score_matrix_f64`] for a matrix of known shape: the
    /// number of rows must equal [`ScoreContext::n_rows`] (the phenotype's
    /// length for the terminal test, the number of nodes otherwise) and
    /// `data.len()` must be `n_rows * n_cols`; otherwise an error is returned
    /// (instead of scoring a mis-shaped matrix).
    pub fn score_matrix_f64_shaped(
        &self,
        data: &[f64],
        n_rows: usize,
        n_cols: usize,
    ) -> Result<Vec<f64>> {
        if n_rows != self.n_rows {
            return Err(Error::InvalidData(format!(
                "{} test: the genotype matrix has {n_rows} rows but the phenotype \
                 (or reconstruction) has {} entries",
                self.test.name(),
                self.n_rows
            )));
        }
        if n_rows.checked_mul(n_cols) != Some(data.len()) {
            return Err(Error::InvalidData(format!(
                "genotype data has {} values but {n_rows} x {n_cols} were expected",
                data.len()
            )));
        }
        self.score_matrix_f64(data)
    }

    /// Score every column of a column-major `f64` matrix with `n_rows()`
    /// rows (`NaN` = `NA`) in parallel.  Errors if the length is not a
    /// multiple of the number of rows; use
    /// [`ScoreContext::score_matrix_f64_shaped`] when the shape is known.
    pub fn score_matrix_f64(&self, data: &[f64]) -> Result<Vec<f64>> {
        let n = self.n_rows;
        if n == 0 || !data.len().is_multiple_of(n) {
            return Err(Error::InvalidData(
                "matrix size is not a multiple of the number of rows".into(),
            ));
        }
        Ok(data
            .par_chunks(n)
            .map_init(|| self.workspace(), |ws, col| self.score_f64(col, ws))
            .collect())
    }
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn phi_combine(a: f64, b: f64, c: f64, d: f64, n0: f64, n1: f64, sum_1mp: f64, sum_p: f64) -> f64 {
    // ((cs((1-P)(1-S)) * cs(P S)) - (cs((1-P) S) * cs(P (1-S)))) / sqrt(cs(1-S) * cs(S) * sum(1-P) * sum(P))
    ((a * b) - (c * d)) / (n0 * n1 * sum_1mp * sum_p).sqrt()
}

/// `terminal.test(snps, phen, correct.prop, categorical)`: score 1 for every
/// locus.  `phen` is the numeric phenotype of the tips, one entry per row of
/// `snps`.
pub fn terminal_scores(snps: &SnpMatrix, phen: &[f64], opts: &ScoreOptions) -> Result<Vec<f64>> {
    ScoreContext::new(Test::Terminal, phen, None, *opts)?.score_matrix(snps)
}

/// `simultaneous.test(snps.rec, phen.rec, tree, categorical)`: score 2 for
/// every locus.  `snps_rec`/`phen_rec` have one row/entry per node (tips
/// first, ids as in the tree).
pub fn simultaneous_scores(
    snps_rec: &SnpMatrix,
    phen_rec: &[f64],
    edges: &Edges,
    opts: &ScoreOptions,
) -> Result<Vec<f64>> {
    ScoreContext::new(Test::Simultaneous, phen_rec, Some(edges), *opts)?.score_matrix(snps_rec)
}

/// `subsequent.test(snps.rec, phen.rec, tree, correct.prop, categorical)`:
/// score 3 for every locus.
pub fn subsequent_scores(
    snps_rec: &SnpMatrix,
    phen_rec: &[f64],
    edges: &Edges,
    opts: &ScoreOptions,
) -> Result<Vec<f64>> {
    ScoreContext::new(Test::Subsequent, phen_rec, Some(edges), *opts)?.score_matrix(snps_rec)
}

/// `assoc.test(snps, phen, tree, test, correct.prop, categorical)` for the
/// three treeWAS tests: `snps`/`phen` are the tip data for
/// [`Test::Terminal`] and the reconstructions at all nodes otherwise.
pub fn assoc_scores(
    test: Test,
    snps: &SnpMatrix,
    phen: &[f64],
    edges: Option<&Edges>,
    opts: &ScoreOptions,
) -> Result<Vec<f64>> {
    ScoreContext::new(test, phen, edges, *opts)?.score_matrix(snps)
}

/// Observed and null scores of one test (`get.assoc.scores` result).
#[derive(Clone, Debug)]
pub struct AssocScores {
    /// `corr.dat`: scores of the real loci.
    pub corr_dat: Vec<f64>,
    /// `corr.sim`: scores of the simulated loci.
    pub corr_sim: Vec<f64>,
}

/// Inputs of [`get_assoc_scores`] for one test.
#[derive(Clone, Copy, Debug)]
pub struct AssocInputs<'a> {
    /// Real genotypes: tips (terminal) or reconstruction of all nodes.
    pub snps: &'a SnpMatrix,
    /// Simulated genotypes (same row convention as `snps`).
    pub snps_sim: &'a SnpMatrix,
    /// Phenotype: tips (terminal) or reconstruction of all nodes.
    pub phen: &'a [f64],
    /// Tree edges (needed by simultaneous/subsequent).
    pub edges: Option<&'a Edges>,
}

/// `get.assoc.scores`: scores of the real and the simulated loci for one
/// test.  (R first collapses duplicated columns with `get.unique.matrix` and
/// expands the scores again afterwards; this does not change any value, so
/// every column is scored directly.)
pub fn get_assoc_scores(
    test: Test,
    inp: &AssocInputs<'_>,
    opts: &ScoreOptions,
) -> Result<AssocScores> {
    let ctx = ScoreContext::new(test, inp.phen, inp.edges, *opts)?;
    Ok(AssocScores {
        corr_dat: ctx.score_matrix(inp.snps)?,
        corr_sim: ctx.score_matrix(inp.snps_sim)?,
    })
}
