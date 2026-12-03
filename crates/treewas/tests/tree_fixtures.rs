//! Compare the Rust `Tree` port against ape/phangorn reference results
//! (`validation/gen_tree_fixtures.R`).

use serde_json::Value;
use treewas::newick::parse;
use treewas::tree::{Order, Tree};

fn load() -> Vec<Value> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/tree/cases.json"
    );
    let txt = std::fs::read_to_string(path).expect("fixture file");
    serde_json::from_str::<Vec<Value>>(&txt).expect("valid json")
}

fn order_of(v: &Value) -> Option<Order> {
    match v.as_str() {
        None => Some(Order::Unspecified),
        Some("cladewise") => Some(Order::Cladewise),
        Some("postorder") => Some(Order::Postorder),
        Some("pruningwise") => Some(Order::Pruningwise),
        _ => None,
    }
}

/// Returns a description of the first mismatch, if any.
fn compare(what: &str, t: &Tree, r: &Value) -> Option<String> {
    let edge: Vec<[u32; 2]> = r["edge"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            let e = e.as_array().unwrap();
            [e[0].as_u64().unwrap() as u32, e[1].as_u64().unwrap() as u32]
        })
        .collect();
    if t.edge_r() != edge {
        return Some(format!(
            "{what}: edge mismatch\n  rust: {:?}\n  R:    {:?}",
            t.edge_r(),
            edge
        ));
    }
    let el: Vec<f64> = r["edge_length"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    if el.len() != t.edge_length.len()
        || el
            .iter()
            .zip(&t.edge_length)
            .any(|(a, b)| (a - b).abs() > 1e-12 * a.abs().max(1.0))
    {
        return Some(format!("{what}: edge_length mismatch"));
    }
    let tips: Vec<&str> = r["tip_label"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap())
        .collect();
    if tips != t.tip_label.iter().map(|s| s.as_str()).collect::<Vec<_>>() {
        return Some(format!("{what}: tip_label mismatch"));
    }
    let nl = r["node_label"].as_array().map(|a| {
        a.iter()
            .map(|x| x.as_str().unwrap().to_string())
            .collect::<Vec<_>>()
    });
    if nl != t.node_label {
        return Some(format!(
            "{what}: node_label mismatch\n  rust: {:?}\n  R:    {:?}",
            t.node_label, nl
        ));
    }
    let re = r["root_edge"].as_f64();
    if re != t.root_edge {
        return Some(format!(
            "{what}: root_edge mismatch {:?} vs {:?}",
            t.root_edge, re
        ));
    }
    if let Some(o) = order_of(&r["order"])
        && o != t.order
    {
        return Some(format!("{what}: order {:?} vs {:?}", t.order, o));
    }
    if r["n_node"].as_u64().unwrap() as usize != t.n_node {
        return Some(format!("{what}: n_node mismatch"));
    }
    None
}

#[test]
fn trees_match_ape() {
    let cases = load();
    assert!(cases.len() > 40);
    let mut failures = Vec::new();
    let mut n_mid = 0;
    let mut n_drop = 0;
    for c in &cases {
        let name = c["name"].as_str().unwrap();
        let nw = c["newick"].as_str().unwrap();
        let read = match parse(nw) {
            Ok(t) => t,
            Err(e) => {
                failures.push(format!("{name}: parse error {e}"));
                continue;
            }
        };
        if let Some(m) = compare(&format!("{name}/read"), &read, &c["read"]) {
            failures.push(m);
            continue;
        }
        assert_eq!(
            read.is_rooted(),
            c["is_rooted"].as_bool().unwrap(),
            "{name}"
        );
        let mut prun = read.clone();
        prun.reorder(Order::Pruningwise).unwrap();
        if let Some(m) = compare(&format!("{name}/prun"), &prun, &c["prun"]) {
            failures.push(m);
            continue;
        }
        let prep = match read.prepare_like_treewas() {
            Ok(t) => t,
            Err(e) => {
                failures.push(format!("{name}: prepare error {e}"));
                continue;
            }
        };
        if c["midpointed"].as_bool().unwrap() {
            n_mid += 1;
        }
        if let Some(m) = compare(&format!("{name}/prep"), &prep, &c["prep"]) {
            failures.push(m);
            continue;
        }
        let mut pp = prep.clone();
        pp.reorder(Order::Pruningwise).unwrap();
        if let Some(m) = compare(&format!("{name}/prep_prun"), &pp, &c["prep_prun"]) {
            failures.push(m);
            continue;
        }
        for (k, d) in c["drops"].as_array().unwrap().iter().enumerate() {
            // jsonlite unboxes single-element vectors
            let labels: Vec<&str> = match d["labels"].as_array() {
                Some(a) => a.iter().map(|x| x.as_str().unwrap()).collect(),
                None => vec![d["labels"].as_str().unwrap()],
            };
            match prep.drop_tips(&labels) {
                Ok(t) => {
                    n_drop += 1;
                    if let Some(m) = compare(&format!("{name}/drop{k}"), &t, &d["result"]) {
                        failures.push(m);
                    }
                }
                Err(e) => failures.push(format!("{name}/drop{k}: error {e}")),
            }
        }
    }
    eprintln!("midpoint cases: {n_mid}, drop cases: {n_drop}");
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
