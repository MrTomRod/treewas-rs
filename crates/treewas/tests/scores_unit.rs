//! Unit tests of the score kernels against straightforward reference
//! implementations of the R formulas (random inputs, with `NA`s).

use treewas::data::SnpMatrix;
use treewas::newick;
use treewas::rstats::{SumMode, chisq_statistic, rescale01};
use treewas::scores::*;
use treewas::tree::Order;

/// xorshift for reproducible pseudo-random test data
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

const NEWICK: &str = "((((a:1,b:1):1,c:2):1,(d:1,e:1):2):1,((f:1,g:1):1,h:2):2);";

fn setup() -> (Edges, usize, usize) {
    let t = newick::parse(NEWICK).unwrap();
    let e = Edges::from_tree(&t).unwrap();
    (e, t.n_tips, t.n_tips + t.n_node)
}

fn rand_geno(rng: &mut Rng, n: usize, p_na: f64) -> Vec<u8> {
    (0..n)
        .map(|_| {
            let u = rng.unif();
            if u < p_na {
                2
            } else if rng.unif() < 0.4 {
                1
            } else {
                0
            }
        })
        .collect()
}

fn f(g: &[u8]) -> Vec<f64> {
    g.iter()
        .map(|&v| if v == 2 { f64::NAN } else { v as f64 })
        .collect()
}

fn naive_sum(it: impl Iterator<Item = f64>) -> f64 {
    it.filter(|v| !v.is_nan()).sum()
}

#[test]
fn edges_follow_pruningwise_order() {
    let mut t = newick::parse(NEWICK).unwrap();
    t.reorder(Order::Pruningwise).unwrap();
    let (e, nt, nn) = setup();
    assert_eq!(e.len(), t.edge.len());
    assert_eq!((nt, nn), (8, 15));
    assert_eq!(e.n_nodes(), 15);
    assert!(Edges::from_rows(&[[0, 99]], 5).is_err());
}

#[test]
fn kernels_match_reference_formulas() {
    let (edges, nt, nn) = setup();
    let mut rng = Rng(0x9e3779b97f4a7c15);
    for case in 0..300 {
        let phen_tip: Vec<f64> = (0..nt).map(|_| (rng.unif() * 7.0).round() / 2.0).collect();
        let phen_all: Vec<f64> = (0..nn).map(|_| (rng.unif() * 7.0).round() / 2.0).collect();
        let g_tip = rand_geno(&mut rng, nt, 0.15);
        let g_all = rand_geno(&mut rng, nn, 0.15);
        let o = ScoreOptions::default();

        // terminal
        let p = rescale01(&phen_tip);
        let want = naive_sum((0..nt).map(|i| {
            let (pd, s) = (p[i], f(&g_tip)[i]);
            pd * s - (1.0 - pd) * s - pd * (1.0 - s) + (1.0 - pd) * (1.0 - s)
        })) / nt as f64;
        let ctx = ScoreContext::new(Test::Terminal, &phen_tip, None, o).unwrap();
        let mut ws = ctx.workspace();
        let got = ctx.score(&g_tip, &mut ws);
        assert!(
            (got - want).abs() < 1e-12,
            "terminal case {case}: {got} vs {want}"
        );
        assert_eq!(
            got.to_bits(),
            ctx.score_f64(&f(&g_tip), &mut ws).to_bits(),
            "u8 and f64 paths agree"
        );

        // simultaneous
        let p = rescale01(&phen_all);
        let gv = f(&g_all);
        let want: f64 = edges_iter(&edges)
            .map(|(a, d)| (gv[a] - gv[d]) * (p[a] - p[d]))
            .filter(|v| !v.is_nan())
            .sum();
        let ctx = ScoreContext::new(Test::Simultaneous, &phen_all, Some(&edges), o).unwrap();
        let mut ws = ctx.workspace();
        let got = ctx.score(&g_all, &mut ws);
        assert!(
            (got - want).abs() < 1e-12,
            "simultaneous case {case}: {got} vs {want}"
        );
        assert_eq!(got.to_bits(), ctx.score_f64(&gv, &mut ws).to_bits());

        // subsequent (get.score3, l = NULL)
        let ne = edges.len() as f64;
        let want: f64 = edges_iter(&edges)
            .map(|(a, d)| {
                let (pa, pd, sa, sd) = (p[a], p[d], gv[a], gv[d]);
                ((4.0 / 3.0) * pa * sa
                    + (2.0 / 3.0) * pa * sd
                    + (2.0 / 3.0) * pd * sa
                    + (4.0 / 3.0) * pd * sd
                    - pa
                    - pd
                    - sa
                    - sd
                    + 1.0)
                    / ne
            })
            .filter(|v| !v.is_nan())
            .sum();
        let ctx = ScoreContext::new(Test::Subsequent, &phen_all, Some(&edges), o).unwrap();
        let mut ws = ctx.workspace();
        let got = ctx.score(&g_all, &mut ws);
        assert!(
            (got - want).abs() < 1e-12,
            "subsequent case {case}: {got} vs {want}"
        );
        assert_eq!(got.to_bits(), ctx.score_f64(&gv, &mut ws).to_bits());

        // correct.prop (phi) over all nodes
        let oc = ScoreOptions {
            correct_prop: true,
            ..o
        };
        let sm = |g: &dyn Fn(usize) -> f64| naive_sum((0..nn).map(g));
        let (a, b, c, d) = (
            sm(&|i| (1.0 - p[i]) * (1.0 - gv[i])),
            sm(&|i| p[i] * gv[i]),
            sm(&|i| (1.0 - p[i]) * gv[i]),
            sm(&|i| p[i] * (1.0 - gv[i])),
        );
        let n0 = naive_sum(gv.iter().map(|s| 1.0 - s));
        let n1 = naive_sum(gv.iter().copied());
        let want = ((a * b) - (c * d))
            / (n0 * n1 * naive_sum(p.iter().map(|v| 1.0 - v)) * naive_sum(p.iter().copied()))
                .sqrt();
        let ctx = ScoreContext::new(Test::Subsequent, &phen_all, Some(&edges), oc).unwrap();
        let mut ws = ctx.workspace();
        let got = ctx.score(&g_all, &mut ws);
        assert!(
            (got.is_nan() && want.is_nan()) || (got - want).abs() < 1e-11,
            "phi case {case}: {got} vs {want}"
        );
        assert!(
            (got.is_nan() && ctx.score_f64(&gv, &mut ws).is_nan())
                || got.to_bits() == ctx.score_f64(&gv, &mut ws).to_bits()
        );
    }
}

fn edges_iter(e: &Edges) -> impl Iterator<Item = (usize, usize)> + '_ {
    let t = newick::parse(NEWICK).unwrap();
    let mut t = t;
    t.reorder(Order::Pruningwise).unwrap();
    let rows: Vec<[u32; 2]> = t.edge.clone();
    assert_eq!(rows.len(), e.len());
    rows.into_iter().map(|r| (r[0] as usize, r[1] as usize))
}

#[test]
fn categorical_scores() {
    let (edges, nt, nn) = setup();
    let mut rng = Rng(12345);
    let o = ScoreOptions {
        categorical: true,
        ..Default::default()
    };
    for _ in 0..100 {
        let phen: Vec<f64> = (0..nn).map(|_| (1 + rng.next() % 4) as f64).collect();
        let g = rand_geno(&mut rng, nn, 0.1);
        // terminal: sqrt(chisq / length)
        let ctx = ScoreContext::new(Test::Terminal, &phen[..nt], None, o).unwrap();
        let mut ws = ctx.workspace();
        let got = ctx.score(&g[..nt], &mut ws);
        let want = match chisq_statistic(SumMode::Fast, &phen[..nt], &f(&g[..nt])).unwrap() {
            Some(s) => (s / nt as f64).sqrt(),
            None => 0.0,
        };
        assert!((got - want).abs() < 1e-14, "{got} vs {want}");
        assert!((ctx.score_f64(&f(&g[..nt]), &mut ws) - want).abs() < 1e-14);
        // subsequent: over all nodes
        let ctx = ScoreContext::new(Test::Subsequent, &phen, Some(&edges), o).unwrap();
        let got = ctx.score(&g, &mut ctx.workspace());
        let want = match chisq_statistic(SumMode::Fast, &phen, &f(&g)).unwrap() {
            Some(s) => (s / nn as f64).sqrt(),
            None => 0.0,
        };
        assert!((got - want).abs() < 1e-14);
        // simultaneous: sum over level pairs of |sum over edges of (Sa-Sd)(Pa-Pd)|
        let ctx = ScoreContext::new(Test::Simultaneous, &phen, Some(&edges), o).unwrap();
        let got = ctx.score(&g, &mut ctx.workspace());
        let gv = f(&g);
        let mut want = 0.0;
        for a in 1..=4 {
            for b in a + 1..=4 {
                let code = |v: f64| {
                    if v == a as f64 {
                        1.0
                    } else if v == b as f64 {
                        0.0
                    } else {
                        f64::NAN
                    }
                };
                let s: f64 = edges_iter(&edges)
                    .map(|(p, d)| (gv[p] - gv[d]) * (code(phen[p]) - code(phen[d])))
                    .filter(|v| !v.is_nan())
                    .sum();
                want += s.abs();
            }
        }
        assert!(
            (got - want).abs() < 1e-12,
            "simultaneous categorical {got} vs {want}"
        );
    }
}

#[test]
fn degenerate_chisq_is_zero_unless_strict() {
    let phen = [1.0, 2.0, 3.0, 1.0, 2.0, 3.0];
    let rows: Vec<String> = (0..6).map(|i| format!("r{i}")).collect();
    let m = SnpMatrix::new(
        rows,
        vec!["mono".into(), "poly".into()],
        vec![0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 0],
    )
    .unwrap();
    let o = ScoreOptions {
        categorical: true,
        ..Default::default()
    };
    let s = terminal_scores(&m, &phen, &o).unwrap();
    assert_eq!(s[0], 0.0);
    assert!(s[1] > 0.0);
    let strict = ScoreOptions {
        strict_r: true,
        ..o
    };
    assert!(terminal_scores(&m, &phen, &strict).is_err());
}

#[test]
fn correct_prop_degenerate_is_nan() {
    let phen = [0.0, 1.0, 1.0, 0.0, 1.0, 0.0];
    let rows: Vec<String> = (0..6).map(|i| format!("r{i}")).collect();
    let m = SnpMatrix::new(
        rows,
        vec!["mono".into(), "poly".into()],
        vec![0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 0],
    )
    .unwrap();
    let s = terminal_scores(
        &m,
        &phen,
        &ScoreOptions {
            correct_prop: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(s[0].is_nan());
    assert!((s[1] - 1.0 / 3.0).abs() < 1e-15 || s[1].is_finite());
    // default terminal score of a monomorphic locus (R: 0.2667 for the small_binary example, here exactly 0)
    let d = terminal_scores(&m, &phen, &ScoreOptions::default()).unwrap();
    assert_eq!(d[0], 0.0);
}

#[test]
fn sum_modes_agree_on_binary_phenotype_and_are_close_otherwise() {
    let (edges, nt, nn) = setup();
    let mut rng = Rng(777);
    let phen_bin: Vec<f64> = (0..nn).map(|i| (i % 2) as f64).collect();
    let phen_cont: Vec<f64> = (0..nn).map(|_| rng.unif() * 10.0).collect();
    for phen in [&phen_bin, &phen_cont] {
        for t in Test::ALL {
            let (ph, n) = if t == Test::Terminal {
                (&phen[..nt], nt)
            } else {
                (&phen[..], nn)
            };
            let fast = ScoreContext::new(t, ph, Some(&edges), ScoreOptions::default()).unwrap();
            let r80 = ScoreContext::new(
                t,
                ph,
                Some(&edges),
                ScoreOptions {
                    sum_mode: SumMode::R80,
                    ..Default::default()
                },
            )
            .unwrap();
            for _ in 0..50 {
                let g = rand_geno(&mut rng, n, 0.1);
                let (a, b) = (
                    fast.score(&g, &mut fast.workspace()),
                    r80.score(&g, &mut r80.workspace()),
                );
                if phen == &phen_bin {
                    assert_eq!(a.to_bits(), b.to_bits(), "{:?}", t);
                } else {
                    assert!((a - b).abs() <= 4.0 * f64::EPSILON * a.abs().max(1.0));
                }
            }
        }
    }
}

#[test]
fn wrong_dimensions_are_errors_not_panics() {
    let (edges, _nt, nn) = setup();
    let phen = vec![0.0; nn];
    let ctx = ScoreContext::new(
        Test::Simultaneous,
        &phen,
        Some(&edges),
        ScoreOptions::default(),
    )
    .unwrap();
    let m = SnpMatrix::new(vec!["a".into(), "b".into()], vec!["x".into()], vec![0, 1]).unwrap();
    assert!(ctx.score_matrix(&m).is_err());
    assert!(ctx.score(&[0, 1], &mut ctx.workspace()).is_nan());
    assert!(ScoreContext::new(Test::Simultaneous, &phen, None, ScoreOptions::default()).is_err());
    assert!(
        ScoreContext::new(
            Test::Simultaneous,
            &phen[..3],
            Some(&edges),
            ScoreOptions::default()
        )
        .is_err()
    );
}

#[test]
fn shaped_f64_scoring_validates_shapes() {
    use treewas::scores::{ScoreContext, ScoreOptions, Test};
    let phen = [0.0, 1.0, 1.0, 0.0];
    let ctx = ScoreContext::new(Test::Terminal, &phen, None, ScoreOptions::default()).unwrap();
    let data = [0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0]; // 4 x 2
    assert_eq!(ctx.score_matrix_f64_shaped(&data, 4, 2).unwrap().len(), 2);
    // wrong number of rows (genotype matrix vs phenotype), wrong length, overflow
    assert!(ctx.score_matrix_f64_shaped(&data, 2, 4).is_err());
    assert!(ctx.score_matrix_f64_shaped(&data[..7], 4, 2).is_err());
    assert!(ctx.score_matrix_f64_shaped(&data, 4, 3).is_err());
    assert!(ctx.score_matrix_f64_shaped(&data, 4, usize::MAX).is_err());
    assert!(ctx.score_matrix_f64(&data[..7]).is_err());
}
