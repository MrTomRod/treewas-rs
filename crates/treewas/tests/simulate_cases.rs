//! Own R fixtures for the null simulation (`validation/gen_simulate_fixtures.R`):
//! Poisson-parameter `n.subs`, continuous-stream (`seed = NULL`) semantics,
//! R's invalid edge order after `midpoint()` (strict mode), plus properties of
//! the corrected propagation and of the `max(n.mts) > l.edge` branch.

use serde_json::Value;
use treewas::data::SnpMatrix;
use treewas::rng::RRng;
use treewas::simulate::{NSubs, NaMask, NullSimulation, SimOptions, apply_na_mask};
use treewas::tree::{Order, Tree};

fn load() -> Vec<Value> {
    let p = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/simulate/cases.json"
    );
    serde_json::from_str(&std::fs::read_to_string(p).expect("fixture")).unwrap()
}

fn ints(v: &Value) -> Vec<i64> {
    match v {
        Value::Array(a) => a.iter().map(|x| x.as_i64().unwrap()).collect(),
        Value::Number(n) => vec![n.as_i64().unwrap()],
        Value::Null => vec![],
        _ => panic!("bad int array"),
    }
}

fn tree_of(c: &Value) -> Tree {
    let t = &c["tree"];
    let edge: Vec<[u32; 2]> = t["edge"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            let e = ints(e);
            [(e[0] - 1) as u32, (e[1] - 1) as u32]
        })
        .collect();
    let len: Vec<f64> = t["edge_length"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    let tips: Vec<String> = t["tip_label"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().to_string())
        .collect();
    Tree::new(tips.len(), edge, len, tips, None, None, Order::Pruningwise).unwrap()
}

fn nsubs_of(c: &Value) -> NSubs {
    let n = &c["n_subs"];
    if let Some(mu) = n.get("poisson") {
        NSubs::Poisson(mu.as_f64().unwrap())
    } else {
        let names: Vec<usize> = ints(&n["names"]).iter().map(|&v| v as usize).collect();
        let counts: Vec<f64> = n["counts"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        NSubs::from_named(names, counts).unwrap()
    }
}

fn plan(c: &Value, strict: bool) -> NullSimulation {
    let tree = tree_of(c);
    let ns = nsubs_of(c);
    let n = c["n_snps"].as_u64().unwrap() as usize;
    let opts = SimOptions {
        strict_r_edge_order: strict,
        ..SimOptions::default()
    };
    match c["seed"].as_i64() {
        Some(s) => NullSimulation::plan(&tree, n, &ns, Some(s as i32), &opts).unwrap(),
        None => {
            let mut rng = RRng::new(c["start_seed"].as_i64().unwrap() as i32);
            NullSimulation::plan_with_rng(&tree, n, &ns, None, &opts, &mut rng).unwrap()
        }
    }
}

fn check_plan(c: &Value, sim: &NullSimulation) {
    let name = c["name"].as_str().unwrap();
    let root: Vec<u8> = c["gen_root"]
        .as_str()
        .unwrap()
        .bytes()
        .map(|b| b - b'0')
        .collect();
    assert_eq!(sim.root(), &root[..], "{name}: gen.root");
    let n_mts: Vec<u32> = ints(&c["n_mts"]).iter().map(|&v| v as u32).collect();
    assert_eq!(sim.n_mts(), &n_mts[..], "{name}: n.mts");
    let init: Vec<u32> = ints(&c["initial_to_repeat"])
        .iter()
        .map(|&v| (v - 1) as u32)
        .collect();
    assert_eq!(
        sim.initial_non_polymorphic(),
        &init[..],
        "{name}: toRepeat0"
    );
    let mut expected: Vec<Vec<u32>> = c["initial_edges_per_locus"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| ints(v).iter().map(|&e| (e - 1) as u32).collect())
        .collect();
    let its = c["redraws"].as_array().unwrap();
    assert_eq!(sim.redraws().len(), its.len(), "{name}: n redraws");
    for (k, it) in its.iter().enumerate() {
        let loci: Vec<u32> = ints(&it["to_repeat"])
            .iter()
            .map(|&v| (v - 1) as u32)
            .collect();
        assert_eq!(sim.redraws()[k].loci, loci, "{name}: iter {k}");
        assert_eq!(
            sim.redraws()[k].seed.map(i64::from),
            it["seed_i"].as_i64(),
            "{name}: seed_i {k}"
        );
        for (pos, &l) in loci.iter().enumerate() {
            expected[l as usize] = ints(&it["edges_per_locus"][pos])
                .iter()
                .map(|&e| (e - 1) as u32)
                .collect();
        }
    }
    for (l, e) in expected.iter().enumerate() {
        assert_eq!(sim.edges(l), &e[..], "{name}: edges of locus {l}");
    }
}

fn check_tips(c: &Value, sim: &NullSimulation) {
    let name = c["name"].as_str().unwrap();
    let m = sim.to_matrix(None).unwrap();
    let rows = c["tips"].as_array().unwrap();
    let labels = c["tip_rows"].as_array().unwrap();
    for (r, row) in rows.iter().enumerate() {
        let i = m.row_index(labels[r].as_str().unwrap()).unwrap();
        for (j, b) in row.as_str().unwrap().bytes().enumerate() {
            assert_eq!(m.get(i, j), b - b'0', "{name}: tip matrix ({r},{j})");
        }
    }
}

/// Independent propagation: parity of hits along the path to the root.
fn naive_tips(tree: &Tree, sim: &NullSimulation, l: usize) -> Vec<u8> {
    let mut parent_edge = vec![usize::MAX; tree.n_nodes()];
    for (e, &[_, c]) in tree.edge.iter().enumerate() {
        parent_edge[c as usize] = e;
    }
    let mut hits = vec![0u8; tree.n_edges()];
    for &e in sim.edges(l) {
        hits[e as usize] ^= 1;
    }
    (0..tree.n_tips)
        .map(|t| {
            let mut v = sim.root()[l];
            let mut node = t;
            while parent_edge[node] != usize::MAX {
                let e = parent_edge[node];
                v ^= hits[e];
                node = tree.edge[e][0] as usize;
            }
            v
        })
        .collect()
}

#[test]
fn poisson_and_continuous_stream_match_r() {
    for c in load() {
        let name = c["name"].as_str().unwrap().to_string();
        if name.starts_with("midpoint_strict") {
            continue;
        }
        let sim = plan(&c, false);
        check_plan(&c, &sim);
        check_tips(&c, &sim);
        eprintln!("ok {name}");
    }
}

#[test]
fn strict_order_reproduces_r_on_midpoint_trees() {
    let mut n = 0;
    for c in load() {
        let name = c["name"].as_str().unwrap().to_string();
        if !name.starts_with("midpoint_strict") {
            continue;
        }
        assert_eq!(c["x_topdown_ok"].as_bool(), Some(false));
        let tree = tree_of(&c);
        assert!(!tree.parent_ids_precede_children());
        let sim = plan(&c, true);
        check_plan(&c, &sim);
        check_tips(&c, &sim);

        // the default (corrected) propagation differs from R's here ...
        let fixed = plan(&c, false);
        let a = sim.to_matrix(None).unwrap();
        let b = fixed.to_matrix(None).unwrap();
        assert_ne!(a, b, "{name}: strict and corrected should differ");
        // ... draws identical edges (same RNG use) and equals the independent propagation
        // (the redraw loop depends on tip states, so only compare un-redrawn loci).
        if fixed.redraws().is_empty() && sim.redraws().is_empty() {
            for l in 0..fixed.n_snps() {
                assert_eq!(fixed.edges(l), sim.edges(l));
            }
        }
        let tree2 = {
            let mut t = tree.clone();
            t.reorder(Order::Pruningwise).unwrap();
            t
        };
        for l in 0..fixed.n_snps() {
            let mut out = vec![0u8; fixed.n_tips()];
            let mut ws = fixed.workspace();
            fixed.tips_into(l, &mut out, &mut ws);
            assert_eq!(out, naive_tips(&tree2, &fixed, l), "{name}: locus {l}");
        }
        eprintln!("ok {name}");
        n += 1;
    }
    assert!(n >= 1);
}

#[test]
fn corrected_propagation_equals_naive_on_all_cases() {
    for c in load() {
        let sim = plan(&c, false);
        let tree = tree_of(&c);
        for l in (0..sim.n_snps()).step_by(7) {
            let mut out = vec![0u8; sim.n_tips()];
            let mut ws = sim.workspace();
            sim.tips_into(l, &mut out, &mut ws);
            assert_eq!(out, naive_tips(&tree, &sim, l));
            // polymorphism filter holds for every locus
            let s: usize = out.iter().map(|&v| v as usize).sum();
            let nmin = tree.n_tips as f64 * 0.01;
            assert!(s as f64 >= nmin && (s as f64) <= tree.n_tips as f64 - nmin);
        }
    }
}

#[test]
fn many_substitutions_sample_with_replacement() {
    let c = load().remove(0);
    let tree = tree_of(&c);
    let l_edge = tree.n_edges();
    // a distribution with loci needing more substitutions than the tree has edges
    let mut counts = vec![0.0; l_edge + 5];
    counts[0] = 50.0;
    counts[l_edge + 4] = 10.0;
    let sim = NullSimulation::plan(
        &tree,
        60,
        &NSubs::from_counts(counts),
        Some(1),
        &SimOptions::default(),
    )
    .unwrap();
    let mut seen_repeat = false;
    for l in 0..60 {
        let e = sim.edges(l);
        assert_eq!(e.len(), sim.n_mts()[l] as usize);
        assert!(e.windows(2).all(|w| w[0] <= w[1]));
        if sim.n_mts()[l] as usize > l_edge {
            seen_repeat |= e.windows(2).any(|w| w[0] == w[1]);
        } else {
            assert!(
                e.windows(2).all(|w| w[0] != w[1]),
                "no repeats without replacement"
            );
        }
        let mut out = vec![0u8; sim.n_tips()];
        let mut ws = sim.workspace();
        sim.tips_into(l, &mut out, &mut ws);
        assert_eq!(
            out,
            naive_tips(&tree, &sim, l),
            "repeated hits flip repeatedly"
        );
    }
    assert!(seen_repeat);
}

#[test]
fn deterministic_and_errors() {
    let c = load().remove(0);
    let tree = tree_of(&c);
    let ns = NSubs::from_counts(vec![5.0, 3.0]);
    let a = NullSimulation::plan(&tree, 100, &ns, Some(9), &SimOptions::default()).unwrap();
    let b = NullSimulation::plan(&tree, 100, &ns, Some(9), &SimOptions::default()).unwrap();
    assert_eq!(a.to_matrix(None).unwrap(), b.to_matrix(None).unwrap());
    assert!(
        NullSimulation::plan(
            &tree,
            100,
            &NSubs::Poisson(0.0),
            Some(9),
            &SimOptions::default()
        )
        .is_err()
    );
    assert!(
        NullSimulation::plan(
            &tree,
            100,
            &NSubs::from_counts(vec![0.0]),
            Some(9),
            &SimOptions::default()
        )
        .is_err()
    );
    // a tree where a locus needs more positive-length edges than exist
    let mut t = tree.clone();
    for (i, l) in t.edge_length.iter_mut().enumerate() {
        if i > 3 {
            *l = 0.0;
        }
    }
    let mut counts = vec![0.0; 10];
    counts[9] = 5.0;
    assert!(
        NullSimulation::plan(
            &t,
            5,
            &NSubs::from_counts(counts),
            Some(1),
            &SimOptions::default()
        )
        .is_err()
    );
    // iteration cap: a locus that can never be polymorphic -> error, not an endless loop
    let opts = SimOptions {
        max_redraw_iterations: 5,
        poly_threshold: 0.6, // needs more than 60% of both alleles: impossible
        ..SimOptions::default()
    };
    assert!(NullSimulation::plan(&tree, 20, &ns, Some(1), &opts).is_err());
}

#[test]
fn na_mask_recycles_real_pattern() {
    let rn: Vec<String> = (0..4).map(|i| format!("r{i}")).collect();
    // 3 real columns with 2 NAs each (the case where R's sapply returns a matrix)
    let real = SnpMatrix::new(
        rn.clone(),
        vec!["a".into(), "b".into(), "c".into()],
        vec![
            2, 1, 2, 0, // a: NA at rows 0,2
            0, 2, 2, 1, // b: NA at rows 1,2
            2, 2, 0, 1, // c: NA at rows 0,1
        ],
    )
    .unwrap();
    let mut sim =
        SnpMatrix::new(rn, (1..=7).map(|i| i.to_string()).collect(), vec![1; 4 * 7]).unwrap();
    apply_na_mask(&mut sim, &real, 0).unwrap();
    let na_rows = |j: usize| -> Vec<usize> { (0..4).filter(|&i| sim.get(i, j) == 2).collect() };
    assert_eq!(na_rows(0), vec![0, 2]);
    assert_eq!(na_rows(1), vec![1, 2]);
    assert_eq!(na_rows(2), vec![0, 1]);
    assert_eq!(na_rows(3), vec![0, 2]);
    assert_eq!(na_rows(6), vec![0, 2]);
    // R's actual (scrambled) result for exactly this input, verified in R 4.5.2:
    // NA rows (0-based) per simulated column
    let mut strict = SnpMatrix::new(
        (0..4).map(|i| format!("r{i}")).collect(),
        (1..=7).map(|i| i.to_string()).collect(),
        vec![1; 4 * 7],
    )
    .unwrap();
    treewas::simulate::apply_na_mask_strict_r(&mut strict, &real).unwrap();
    let r_rows = [0usize, 2, 1, 2, 0, 1, 0];
    for (j, &r) in r_rows.iter().enumerate() {
        let na: Vec<usize> = (0..4).filter(|&i| strict.get(i, j) == 2).collect();
        assert_eq!(na, vec![r], "strict R column {j}");
    }
    // chunked application equals whole application
    let mask = NaMask::new(&real);
    let mut col = vec![1u8; 4];
    mask.apply_to_col(&mut col, 4); // 4 mod 3 = 1
    assert_eq!(col, vec![1, 2, 2, 1]);
}
