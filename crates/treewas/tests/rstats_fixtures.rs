//! `rstats` against the R reference (`_components/stats_helpers.json`).

use serde_json::Value;
use treewas::rstats::*;

fn load() -> Value {
    let p = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/pipeline/_components/stats_helpers.json"
    );
    serde_json::from_str(&std::fs::read_to_string(p).expect("fixture")).expect("json")
}

fn num(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::String(s) => match s.as_str() {
            "NA" | "NaN" => f64::NAN,
            "Inf" => f64::INFINITY,
            "-Inf" => f64::NEG_INFINITY,
            o => o.parse().unwrap(),
        },
        Value::Null => f64::NAN,
        _ => panic!("not a number: {v}"),
    }
}

fn nums(v: &Value) -> Vec<f64> {
    match v.as_array() {
        Some(a) => a.iter().map(num).collect(),
        None => vec![num(v)],
    }
}

fn same(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits()
}

#[test]
fn quantile_type7_bit_exact() {
    let fx = load();
    for c in fx["quantile"].as_array().unwrap() {
        let x = nums(&c["x"]);
        let p = nums(&c["probs"]);
        let want = nums(&c["type7"]);
        let got = quantile7(&x, &p).unwrap();
        for (k, (g, w)) in got.iter().zip(&want).enumerate() {
            assert!(same(*g, *w), "{} prob #{k}: {g} vs {w}", c["name"]);
        }
    }
}

#[test]
fn ecdf_and_p_values_bit_exact() {
    let fx = load();
    for c in fx["ecdf"].as_array().unwrap() {
        let x = nums(&c["x"]);
        let q = nums(&c["q"]);
        let e = Ecdf::new(&x).unwrap();
        let want = nums(&c["ecdf"]);
        let want1 = nums(&c["one_minus_ecdf"]);
        let want_p = nums(&c["get_p_vals_fisherFALSE"]);
        for (k, &qq) in q.iter().enumerate() {
            assert!(same(e.eval(qq), want[k]), "{} ecdf {k}", c["name"]);
            assert!(same(1.0 - e.eval(qq), want1[k]), "{} 1-ecdf {k}", c["name"]);
        }
        // .get.p.vals uses abs() of both vectors
        let ax: Vec<f64> = x.iter().map(|v| v.abs()).collect();
        let aq: Vec<f64> = q.iter().map(|v| v.abs()).collect();
        let got = Ecdf::new(&ax).unwrap().one_minus_eval(&aq);
        for (g, w) in got.iter().zip(&want_p) {
            assert!(same(*g, *w), "{} p-vals", c["name"]);
        }
    }
}

#[test]
fn density_grid_matches_r() {
    let fx = load();
    let mut max_rel: f64 = 0.0;
    for c in fx["density"].as_array().unwrap() {
        let x = nums(&c["x"]);
        let g = density_grid(&x).unwrap();
        let bw = num(&c["bw"]);
        max_rel = max_rel.max(((g.bw - bw) / bw).abs());
        assert!(
            ((g.bw - bw) / bw).abs() < 1e-14,
            "{} bw {} vs {}",
            c["name"],
            g.bw,
            bw
        );
        let gx = nums(&c["grid_x"]);
        assert_eq!(g.x.len(), gx.len());
        for (a, b) in g.x.iter().zip(&gx) {
            assert!(
                ((a - b) / b).abs() < 1e-13 || (a - b).abs() < 1e-15,
                "grid {a} vs {b}"
            );
        }
        let probs = nums(&c["probs"]);
        let want = nums(&c["quantile_of_grid_x"]);
        let got = quantile7(&g.x, &probs).unwrap();
        for (a, b) in got.iter().zip(&want) {
            assert!((a - b).abs() <= 1e-13 * b.abs().max(1e-3), "q {a} vs {b}");
        }
        assert!(((bw_nrd0(&x).unwrap() - num(&c["bw_nrd0"])) / bw).abs() < 1e-14);
    }
    eprintln!("density bw max rel err {max_rel:e}");
}

#[test]
fn p_adjust_bit_exact() {
    let fx = load();
    for c in fx["p_adjust"].as_array().unwrap() {
        let p = nums(&c["p"]);
        for (key, mult) in [("fdr_n_len", 1usize), ("fdr_n_3len", 3)] {
            let got = p_adjust_bh(&p, p.len() * mult).unwrap();
            let want = nums(&c[key]);
            for (g, w) in got.iter().zip(&want) {
                assert!(same(*g, *w), "{} {key}: {g} vs {w}", c["name"]);
            }
        }
    }
}

#[test]
fn chisq_matches_r() {
    let fx = load();
    for mode in [SumMode::Fast, SumMode::R80] {
        for c in fx["chisq"].as_array().unwrap() {
            let x = nums(&c["x"]);
            let y = nums(&c["y"]);
            let got = chisq_statistic(mode, &x, &y).unwrap();
            if c.get("error").map(|e| !e.is_null()).unwrap_or(false) {
                assert!(got.is_none(), "{}", c["name"]);
            } else {
                let w = num(&c["statistic"]);
                let g = got.unwrap();
                if mode == SumMode::R80 {
                    assert!(same(g, w), "{} {g} vs {w}", c["name"]);
                } else {
                    assert!(
                        (g - w).abs() <= 1e-15 * w.abs().max(1.0),
                        "{} {g} vs {w}",
                        c["name"]
                    );
                }
            }
        }
    }
}

#[test]
fn rescale_bit_exact() {
    let fx = load();
    for c in fx["rescale"].as_array().unwrap() {
        let x = nums(&c["x"]);
        let want = nums(&c["rescale_0_1"]);
        let got = rescale01(&x);
        for (g, w) in got.iter().zip(&want) {
            assert!(same(*g, *w), "{:?}: {g} vs {w}", x);
        }
    }
}

#[test]
fn order_decreasing_is_stable() {
    let o = order_decreasing(&[1.0, 3.0, 3.0, f64::NAN, 2.0, 3.0]);
    assert_eq!(o, vec![1, 2, 5, 4, 0, 3]);
}

#[test]
fn long_double_matches_sequential_extended_sum() {
    // Compare against a straightforward big-integer reference: sum of k
    // doubles with exponent spread forcing 64-bit rounding.
    let terms: Vec<f64> = (0..2000)
        .map(|i| ((i * 7919) % 1000) as f64 / 997.0 - 0.5)
        .collect();
    let mut a = LongDouble::zero();
    let mut d = DdSum::zero();
    for &t in &terms {
        a.add(t);
        d.add(t);
    }
    let (x, y) = (a.value(), d.value());
    assert!(
        (x - y).abs() <= 4.0 * f64::EPSILON * y.abs().max(1.0),
        "{x} vs {y}"
    );
}

#[test]
fn long_double_matches_c_x87() {
    use std::io::Read;
    let p = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/rstats/long_double_vectors.txt.gz"
    );
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut n = 0;
    for l in text.lines() {
        let (lhs, rhs) = l.split_once(" = ").unwrap();
        let mut a = LongDouble::zero();
        for h in lhs.split(' ').skip(1) {
            a.add(f64::from_bits(u64::from_str_radix(h, 16).unwrap()));
        }
        assert_eq!(
            a.value().to_bits(),
            u64::from_str_radix(rhs, 16).unwrap(),
            "line {n}"
        );
        n += 1;
    }
    assert!(n >= 800);
}
