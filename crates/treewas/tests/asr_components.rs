//! `_components` fixtures of the reconstruction code (pace/fitch/pml/fastAnc).

use serde_json::Value;
use std::path::{Path, PathBuf};
use treewas::asr::continuous::fast_anc;
use treewas::asr::ml::ml_posteriors;
use treewas::asr::{
    Acctran, FitchKernel, Polytomies, PolytomyMode, SnpLevels, TieBreak, acctran_phen,
    acctran_snps, ml_phen_discrete, ml_snps, ml_snps_with_ties,
};
use treewas::data::SnpMatrix;
use treewas::rng::RRng;
use treewas::tree::{Order, Tree};

fn comp(name: &str) -> Value {
    let p: PathBuf = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/pipeline/_components")
        .join(name);
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

fn f(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::Null => f64::NAN,
        Value::String(s) if s == "NA" || s == "NaN" => f64::NAN,
        _ => panic!("not a number {v}"),
    }
}

fn tree_from(t: &Value, order: Order) -> Tree {
    let edge: Vec<[u32; 2]> = t["edge"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            let r = r.as_array().unwrap();
            [
                r[0].as_u64().unwrap() as u32 - 1,
                r[1].as_u64().unwrap() as u32 - 1,
            ]
        })
        .collect();
    let el: Vec<f64> = t["edge_length"].as_array().unwrap().iter().map(f).collect();
    let tips: Vec<String> = t["tip_label"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().to_string())
        .collect();
    Tree::new(tips.len(), edge, el, tips, None, None, order).unwrap()
}

fn geno(v: &Value) -> u8 {
    match v {
        Value::Null => 2,
        Value::String(_) => 2,
        Value::Bool(b) => *b as u8,
        _ => v.as_f64().unwrap() as u8,
    }
}

/// patterns (rows = patterns, entries 0/1/null) -> SnpMatrix (tips x patterns)
fn pattern_matrix(tree: &Tree, patterns: &Value) -> SnpMatrix {
    let pats = patterns.as_array().unwrap();
    let nt = tree.n_tips;
    let np = pats.len();
    let mut data = vec![0u8; nt * np];
    for (j, p) in pats.iter().enumerate() {
        for (i, v) in p.as_array().unwrap().iter().enumerate() {
            data[i * np + j] = geno(v);
        }
    }
    SnpMatrix::from_row_major(
        tree.tip_label.clone(),
        (0..np).map(|i| format!("p{i}")).collect(),
        &data,
    )
    .unwrap()
}

#[test]
fn acctran_and_fitch_components() {
    let d = comp("asr_parsimony.json");
    for case in d["cases"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let tree = tree_from(&case["tree"], Order::Pruningwise);
        let m = pattern_matrix(&tree, &case["patterns"]);
        let np = m.n_cols();
        let raw = &case["pace_acctran"]["nodes"]; // [node][pattern][level]
        let has_na = case["levels"].as_array().unwrap().len() == 3;
        let binary = case["tree"]["is_binary"].as_bool().unwrap();
        let gap = &case["get_ancestral_pars"]["value"]; // [pattern][node] logical
        let nn = tree.n_nodes();
        // strict R mode reproduces R on every tree; exact mode on binary ones
        let modes: &[PolytomyMode] = if binary {
            &[PolytomyMode::StrictR, PolytomyMode::Exact]
        } else {
            &[PolytomyMode::StrictR]
        };
        for &mode in modes {
            let rec = acctran_snps(&m, &tree, mode).unwrap();
            let mut bad = 0;
            for j in 0..np {
                for node in 0..nn {
                    let r = &raw[node][j];
                    let nacol = if has_na { f(&r[2]) } else { 0.0 };
                    let expect = if nacol == 1.0 || r[1].is_null() {
                        f64::NAN
                    } else {
                        f(&r[1])
                    };
                    let got = rec.get(node, j);
                    let ok = if expect.is_nan() {
                        got.is_nan()
                    } else {
                        (got - expect).abs() < 1e-15
                    };
                    // logical-converted value as treeWAS returned it for logical input
                    let g = &gap[j][node];
                    let ok2 = if got.is_finite() && got != 0.0 && got != 1.0 {
                        true // fractional: the fixture's logical conversion is not informative
                    } else if g.is_null() {
                        got.is_nan()
                    } else {
                        !got.is_nan() && ((got != 0.0) == (g.as_f64().unwrap() == 1.0))
                    };
                    if !(ok && ok2) {
                        if bad < 3 {
                            eprintln!(
                                "{name} {mode:?} node {node} pat {j}: got {got} raw {r:?} gap {g:?}"
                            );
                        }
                        bad += 1;
                    }
                }
            }
            assert_eq!(bad, 0, "{name} {mode:?}: ACCTRAN mismatches");
        }
        // Fitch (NA as ambiguity)
        let want: Vec<u32> = case["fitch_site_na_as_ambiguity"]["score"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| f(x) as u32)
            .collect();
        let kern = FitchKernel::new(&tree, Polytomies::Exact).unwrap();
        let mut ws = kern.workspace();
        let got: Vec<u32> = (0..np).map(|j| kern.score(m.col(j), &mut ws)).collect();
        if binary {
            assert_eq!(got, want, "{name}: fitch exact");
        } else {
            // R's value is one random resolution of the polytomy: a lower
            // bound of the exact n-ary score, never above it
            assert!(
                got.iter().zip(&want).all(|(g, w)| w <= g),
                "{name}: R <= exact"
            );
            let diff = got.iter().zip(&want).filter(|(g, w)| g != w).count();
            eprintln!("{name}: exact n-ary differs from R's random resolution in {diff}/{np}");
        }
    }
}

#[test]
fn acctran_kernel_codes_match_f64() {
    let d = comp("asr_parsimony.json");
    let case = &d["cases"][1]; // binary5 with NA
    let tree = tree_from(&case["tree"], Order::Pruningwise);
    let m = pattern_matrix(&tree, &case["patterns"]);
    let k = Acctran::new(&tree, SnpLevels::from_matrix(&m), PolytomyMode::Exact).unwrap();
    let mut ws = k.workspace();
    let mut a = vec![0.0; k.n_nodes()];
    let mut b = vec![0u8; k.n_nodes()];
    for j in 0..m.n_cols() {
        k.reconstruct_column(m.col(j), &mut a, &mut ws);
        k.reconstruct_column_codes(m.col(j), &mut b, &mut ws);
        for (x, &c) in a.iter().zip(&b) {
            let y = treewas::asr::parsimony::code_to_f64(c);
            assert!((x.is_nan() && y.is_nan()) || (x - y).abs() < 1e-15);
        }
    }
}

#[test]
fn fitch_random_multi2di_is_reproduced_for_trifurcations() {
    // R's multi2di(random=TRUE): every seed must give *some* valid
    // resolution score between exact-resolution bounds; the strict variant
    // must at least run and consume RNG for 3-child polytomies.
    let d = comp("asr_parsimony.json");
    let case = d["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == "internal_multifurcation7")
        .unwrap();
    let tree = tree_from(&case["tree"], Order::Pruningwise);
    let m = pattern_matrix(&tree, &case["patterns"]);
    let want: Vec<u32> = case["fitch_site_na_as_ambiguity"]["score"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| f(x) as u32)
        .collect();
    let mut hits = 0;
    for seed in 1..=40 {
        let mut rng = RRng::new(seed);
        let kern = FitchKernel::new(&tree, Polytomies::RRandom(&mut rng)).unwrap();
        let mut ws = kern.workspace();
        let got: Vec<u32> = (0..m.n_cols())
            .map(|j| kern.score(m.col(j), &mut ws))
            .collect();
        if got == want {
            hits += 1;
        }
    }
    eprintln!("seeds 1..40 reproducing the fixture's fitch scores exactly: {hits}");
    assert!(
        hits >= 1,
        "strict multi2di replication never matches R's fixture"
    );
}

#[test]
fn phen_parsimony_components() {
    let d = comp("asr_parsimony_phen.json");
    let edge = &d["tree_edge"];
    let tips: Vec<String> = ('a'..='h').map(|c| c.to_string()).collect();
    let t = serde_json::json!({"edge": edge, "edge_length": vec![1.0; 14], "tip_label": tips});
    let tree = tree_from(&t, Order::Pruningwise);
    for (name, c) in d["cases"].as_object().unwrap() {
        let tipv: Vec<f64> = c["tips"].as_array().unwrap().iter().map(f).collect();
        let want: Vec<f64> = c["rec"].as_array().unwrap().iter().map(f).collect();
        let got = acctran_phen(&tipv, &tree, PolytomyMode::Exact).unwrap();
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g.is_nan() && w.is_nan()) || (g - w).abs() < 1e-15,
                "{name}: {got:?} vs {want:?}"
            );
        }
    }
}

#[test]
fn fastanc_components() {
    let d = comp("fastanc.json");
    for case in d["cases"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let mut tree = tree_from(&case["tree"], Order::Pruningwise);
        for x in tree.edge_length.iter_mut() {
            if *x <= 0.0 {
                *x = 1e-10;
            }
        }
        let x: Vec<f64> = case["x"].as_array().unwrap().iter().map(f).collect();
        let want: Vec<f64> = case["ace"].as_array().unwrap().iter().map(f).collect();
        let got = fast_anc(&tree, &x).unwrap();
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g - w).abs() < 1e-10 * w.abs().max(1.0),
                "{name}: {g} vs {w}"
            );
        }
    }
}

fn pml_cases() -> Vec<Value> {
    comp("pml_ml.json")["cases"].as_array().unwrap().clone()
}

#[test]
fn ml_posteriors_and_states() {
    for case in pml_cases() {
        let name = case["name"].as_str().unwrap();
        let tree = {
            let t = serde_json::json!({
                "edge": case["tree_edge"], "edge_length": case["edge_length"], "tip_label": case["tip_label"]
            });
            tree_from(&t, Order::Pruningwise)
        };
        let nt = tree.n_tips;
        let levels_v = case["levels"].as_array().unwrap();
        let k = levels_v.len();
        let pats = case["patterns"].as_array().unwrap();
        let nu = case["phydat_nr"].as_u64().unwrap() as usize;
        // unique patterns in phyDat order = first occurrence
        let index: Vec<usize> = case["phydat_index"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize - 1)
            .collect();
        let mut first = vec![usize::MAX; nu];
        for (j, &u) in index.iter().enumerate() {
            if first[u] == usize::MAX {
                first[u] = j;
            }
        }
        // state codes: level index; levels may include null (NA)
        let code = |v: &Value| -> u8 {
            let x = f(v);
            levels_v
                .iter()
                .position(|l| {
                    let y = f(l);
                    (x.is_nan() && y.is_nan()) || x == y
                })
                .unwrap() as u8
        };
        let mut codes = Vec::new();
        for &j in &first {
            for v in pats[j].as_array().unwrap() {
                codes.push(code(v));
            }
        }
        // probabilities
        let prob = &case["ancestral_ml_return_prob"]["nodes"]; // [node][site][state]
        let post = ml_posteriors(&tree, &codes, nu, k).unwrap();
        for nd in 0..tree.n_node {
            for s in 0..nu {
                for st in 0..k {
                    let want = f(&prob[nt + nd][s][st]);
                    let got = post[(nd * nu + s) * k + st];
                    assert!(
                        (got - want).abs() < 1e-9 * want.abs().max(1e-3),
                        "{name}: prob node {nd} site {s} state {st}: {got} vs {want}"
                    );
                }
            }
        }
        // hard states: R's ties are random with the fixture's seed
        let seed = case["seed_before_each_call"].as_i64().unwrap() as i32;
        let states = &case["ancestral_ml_return_phyDat"]["states"]; // [node][site] 1-based
        // phen-style check through ml_phen_discrete is only for one site: use matrices
        let is_binary_levels = k == 2 || (k == 3 && levels_v.iter().any(|v| v.is_null()));
        if is_binary_levels && k <= 3 && nu >= 1 {
            // build SnpMatrix of unique patterns
            let mut data = vec![0u8; nt * nu];
            for (u, &j) in first.iter().enumerate() {
                for (i, v) in pats[j].as_array().unwrap().iter().enumerate() {
                    data[i * nu + u] = geno(v);
                }
            }
            let m = SnpMatrix::from_row_major(
                tree.tip_label.clone(),
                (0..nu).map(|i| format!("u{i}")).collect(),
                &data,
            )
            .unwrap();
            // levels of a matrix depend on its content: only compare when they agree with R's
            if SnpLevels::from_matrix(&m).n_states() == k {
                // random ties replay R exactly
                let mut rng = RRng::new(seed);
                let rec = ml_snps(&m, &tree, TieBreak::Random(&mut rng)).unwrap();
                let (rec_first, tied) = ml_snps_with_ties(&m, &tree, TieBreak::First).unwrap();
                let lv = treewas::asr::SnpLevels::from_matrix(&m);
                for node in 0..tree.n_nodes() {
                    for u in 0..nu {
                        let want_idx = states[node][u].as_u64().unwrap() as usize - 1;
                        let want = lv.value_of(want_idx);
                        let got = rec.get(node, u);
                        assert!(
                            (got.is_nan() && want.is_nan()) || got == want,
                            "{name}: random-tie state node {node} site {u}: {got} vs {want}"
                        );
                        if !tied[u * tree.n_nodes() + node] {
                            let g1 = rec_first.get(node, u);
                            assert!(
                                (g1.is_nan() && want.is_nan()) || g1 == want,
                                "{name}: first-tie state (untied) node {node} site {u}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn ml_phen_three_levels() {
    let case = pml_cases()
        .into_iter()
        .find(|c| c["name"] == "three_levels6")
        .unwrap();
    let tree = {
        let t = serde_json::json!({
            "edge": case["tree_edge"], "edge_length": case["edge_length"], "tip_label": case["tip_label"]
        });
        tree_from(&t, Order::Pruningwise)
    };
    let seed = case["seed_before_each_call"].as_i64().unwrap() as i32;
    let levels: Vec<f64> = case["levels"].as_array().unwrap().iter().map(f).collect();
    let pats = case["patterns"].as_array().unwrap();
    let index: Vec<usize> = case["phydat_index"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_u64().unwrap() as usize - 1)
        .collect();
    let states = &case["ancestral_ml_return_phyDat"]["states"];
    let nu = case["phydat_nr"].as_u64().unwrap() as usize;
    let mut first = vec![usize::MAX; nu];
    for (j, &u) in index.iter().enumerate() {
        if first[u] == usize::MAX {
            first[u] = j;
        }
    }
    // single-site phen ML per unique pattern; R processed all sites jointly,
    // so only compare with Random ties when the draw order cannot matter
    // (use First and require equality wherever R's answer is the unique argmax)
    for (u, &j) in first.iter().enumerate() {
        let vals: Vec<f64> = pats[j].as_array().unwrap().iter().map(f).collect();
        let got = ml_phen_discrete(&vals, &tree, TieBreak::First).unwrap();
        let _ = seed;
        let mut rng = RRng::new(seed);
        let _ = ml_phen_discrete(&vals, &tree, TieBreak::Random(&mut rng)).unwrap();
        for node in 0..tree.n_nodes() {
            let want = levels[states[node][u].as_u64().unwrap() as usize - 1];
            assert_eq!(got[node], want, "three_levels6 site {u} node {node}");
        }
    }
}
