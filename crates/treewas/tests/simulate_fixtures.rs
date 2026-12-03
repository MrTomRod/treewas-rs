//! Compare the null SNP simulation against the R pipeline fixtures
//! (`validation/gen_fixtures.R`): root genotypes, `n.mts`, redraw iterations,
//! sampled edges, the simulated tip matrix and its NA-masked version.

use std::io::Read;
use std::path::{Path, PathBuf};

use serde_json::Value;
use treewas::data::SnpMatrix;
use treewas::io::{SnpReadOptions, read_snp_matrix};
use treewas::simulate::{NSubs, NullSimulation, SimOptions, apply_na_mask, apply_na_mask_strict_r};
use treewas::tree::{Order, Tree};

fn root_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pipeline")
}

fn ref_root_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pipeline_reference")
}

/// Files identical to upstream's are not stored in `pipeline_reference`:
/// fall back to the same path under `pipeline`.
fn resolve(p: &Path) -> PathBuf {
    let gz = PathBuf::from(format!("{}.gz", p.display()));
    if p.exists() || gz.exists() {
        return p.to_path_buf();
    }
    PathBuf::from(
        p.to_string_lossy()
            .replacen("pipeline_reference", "pipeline", 1),
    )
}

fn read_text(p: &Path) -> Option<String> {
    let p = &resolve(p);
    let gz = PathBuf::from(format!("{}.gz", p.display()));
    if p.exists() {
        return std::fs::read_to_string(p).ok();
    }
    if gz.exists() {
        let f = std::fs::File::open(gz).ok()?;
        let mut s = String::new();
        flate2::read::GzDecoder::new(f)
            .read_to_string(&mut s)
            .ok()?;
        return Some(s);
    }
    None
}

fn read_json(p: &Path) -> Option<Value> {
    read_text(p).map(|t| serde_json::from_str(&t).expect("valid json"))
}

fn ints(v: &Value) -> Vec<i64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_i64().unwrap())
        .collect()
}

fn load_tree(dir: &Path) -> Tree {
    let t = read_json(&dir.join("tree.json")).expect("tree.json");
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
    assert_eq!(t["order"].as_str(), Some("pruningwise"));
    Tree::new(tips.len(), edge, len, tips, None, None, Order::Pruningwise).unwrap()
}

fn load_nsubs(dir: &Path) -> NSubs {
    let n = read_json(&dir.join("n_subs.json")).expect("n_subs.json");
    let counts: Vec<f64> = n["n_subs_passed_to_snp_sim"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    let names: Vec<usize> = n["n_subs_names"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().parse().unwrap())
        .collect();
    NSubs::from_named(names, counts).unwrap()
}

fn bits(s: &str) -> Vec<u8> {
    s.bytes().map(|b| b - b'0').collect()
}

fn read_matrix(p: &Path) -> Option<SnpMatrix> {
    let p = &resolve(p);
    let gz = PathBuf::from(format!("{}.gz", p.display()));
    let path = if p.exists() { p.to_path_buf() } else { gz };
    path.exists()
        .then(|| read_snp_matrix(&path, &SnpReadOptions::default()).unwrap())
}

/// Dataset directories (upstream and reference R) that contain a simulation dump.
fn sim_dirs() -> Vec<PathBuf> {
    let mut out = Vec::new();
    for root in [root_dir(), ref_root_dir()] {
        sim_dirs_in(&root, &mut out);
    }
    out
}

fn sim_dirs_in(root: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(root).unwrap() {
        let d = e.unwrap().path();
        if d.file_name().unwrap().to_string_lossy().starts_with('_') {
            continue;
        }
        let mut cands = vec![d.clone()];
        if let Ok(vs) = std::fs::read_dir(d.join("variants")) {
            cands.extend(vs.map(|v| v.unwrap().path()));
        }
        for c in cands {
            if c.join("sim/internals.json").exists() || c.join("sim/internals.json.gz").exists() {
                out.push(c);
            }
        }
    }
    out.sort();
}

fn check(dir: &Path) -> String {
    let reference = dir.starts_with(ref_root_dir());
    let name = format!(
        "{}{}",
        if reference { "reference:" } else { "upstream:" },
        dir.strip_prefix(if reference {
            ref_root_dir()
        } else {
            root_dir()
        })
        .unwrap()
        .display()
    );
    let int = read_json(&dir.join("sim/internals.json")).unwrap();
    let meta = read_json(&dir.join("meta.json")).unwrap();
    let seed = meta["seed"].as_i64().unwrap() as i32;
    let tree = load_tree(dir);
    let n_subs = load_nsubs(dir);
    let n_snps = int["gen_size"].as_u64().unwrap() as usize;
    // upstream R's edge order is not a valid root-to-tips order for some trees (see tree.json)
    let t_json = read_json(&dir.join("tree.json")).expect("tree.json");
    let upstream_order_bug = !reference && t_json["x_topdown_ok"].as_bool() == Some(false);
    let opts = SimOptions {
        strict_r_edge_order: upstream_order_bug,
        ..SimOptions::default()
    };
    let sim = NullSimulation::plan(&tree, n_snps, &n_subs, Some(seed), &opts)
        .unwrap_or_else(|e| panic!("{name}: plan failed: {e}"));

    // gen.root, n.mts
    assert_eq!(
        sim.root(),
        &bits(int["gen_root_bits"].as_str().unwrap())[..],
        "{name}: gen.root"
    );
    let n_mts: Vec<u32> = ints(&int["n_mts"]).iter().map(|&v| v as u32).collect();
    assert_eq!(sim.n_mts(), &n_mts[..], "{name}: n.mts");

    let gt = int["branch_max_n_mts_gt_l_edge"].as_bool().unwrap();
    if gt && !reference {
        // upstream R's own behaviour is invalid here: only check invariants
        for (l, &m) in n_mts.iter().enumerate().take(n_snps) {
            assert_eq!(sim.edges(l).len(), m as usize);
        }
        return format!("{name}: n.mts>l.edge branch, invariants only");
    }

    // redraw loop
    let its = int["redraw_iterations"].as_array().unwrap();
    assert_eq!(sim.redraws().len(), its.len(), "{name}: redraw iterations");
    let init: Vec<u32> = ints(&int["initial_to_repeat"])
        .iter()
        .map(|&v| (v - 1) as u32)
        .collect();
    assert_eq!(
        sim.initial_non_polymorphic(),
        &init[..],
        "{name}: toRepeat0"
    );
    let init_edges = int["initial_edges_per_locus"].as_array().unwrap();
    let mut expected: Vec<Vec<u32>> = init_edges
        .iter()
        .map(|v| ints(v).iter().map(|&e| (e - 1) as u32).collect())
        .collect();
    for (k, it) in its.iter().enumerate() {
        let loci: Vec<u32> = ints(&it["to_repeat"])
            .iter()
            .map(|&v| (v - 1) as u32)
            .collect();
        assert_eq!(sim.redraws()[k].loci, loci, "{name}: iter {k} loci");
        assert_eq!(
            sim.redraws()[k].seed.map(i64::from),
            it["seed_i"].as_i64(),
            "{name}: iter {k} seed"
        );
        for (pos, &l) in loci.iter().enumerate() {
            expected[l as usize] = ints(&it["edges_per_locus"][pos])
                .iter()
                .map(|&e| (e - 1) as u32)
                .collect();
        }
    }
    for (l, want) in expected.iter().enumerate().take(n_snps) {
        assert_eq!(sim.edges(l), &want[..], "{name}: edges of locus {l}");
    }

    // tip matrices
    let mut checked = String::new();
    if let Some(raw) = read_matrix(&dir.join("sim/snps_sim_raw.tsv")) {
        let m = sim.to_matrix(Some(raw.row_names())).unwrap();
        assert_eq!(m.n_cols(), raw.n_cols());
        for r in 0..m.n_rows() {
            let rr = raw.row_index(&m.row_names()[r]).expect("row name");
            for j in 0..m.n_cols() {
                assert_eq!(m.get(r, j), raw.get(rr, j), "{name}: raw ({r},{j})");
            }
        }
        checked.push_str("raw matrix");
        if let (Some(clean), Some(masked)) = (
            read_matrix(&dir.join("snps_clean.tsv")),
            read_matrix(&dir.join("sim/snps_sim.tsv")),
        ) {
            let mut m2 = m.clone();
            // align real rows to simulated rows
            let order: Vec<usize> = m2
                .row_names()
                .iter()
                .map(|n| clean.row_index(n).expect("clean row"))
                .collect();
            let clean = clean.select_rows(&order).unwrap();
            if reference {
                apply_na_mask(&mut m2, &clean, 0).unwrap();
            } else {
                // identical to the intended mask except R's matrix-simplification quirk
                apply_na_mask_strict_r(&mut m2, &clean).unwrap();
            }
            for r in 0..m2.n_rows() {
                let rr = masked.row_index(&m2.row_names()[r]).unwrap();
                for j in 0..m2.n_cols() {
                    assert_eq!(m2.get(r, j), masked.get(rr, j), "{name}: masked ({r},{j})");
                }
            }
            checked.push_str(" + NA-masked matrix");
        }
    } else if let Some(hex) = read_text(&dir.join("sim/snps_sim_raw.hex")) {
        // example dataset: bit-packed full matrix (4 loci per hex digit)
        let m = sim.to_matrix(None).unwrap();
        let mut n = 0;
        for line in hex.lines() {
            let (label, h) = line.split_once('\t').unwrap();
            let r = m.row_index(label).expect("row");
            for (c, ch) in h.chars().enumerate() {
                let v = ch.to_digit(16).unwrap();
                for b in 0..4 {
                    let j = c * 4 + b;
                    if j < m.n_cols() {
                        assert_eq!(
                            m.get(r, j) as u32,
                            (v >> (3 - b)) & 1,
                            "{name}: hex ({r},{j})"
                        );
                    }
                }
            }
            n += 1;
        }
        assert_eq!(n, m.n_rows());
        checked.push_str("hex matrix");
        // NA-masked first 2000 columns (real data has missing values)
        if let (Some(clean), Some(masked)) = (
            read_matrix(&dir.join("snps_clean.tsv")),
            read_matrix(&dir.join("sim/snps_sim_first2000.tsv")),
        ) {
            let order: Vec<usize> = m
                .row_names()
                .iter()
                .map(|n| clean.row_index(n).expect("clean row"))
                .collect();
            let clean = clean.select_rows(&order).unwrap();
            let mut m2 = m.clone();
            apply_na_mask(&mut m2, &clean, 0).unwrap();
            for r in 0..m2.n_rows() {
                let rr = masked.row_index(&m2.row_names()[r]).unwrap();
                for j in 0..masked.n_cols() {
                    assert_eq!(m2.get(r, j), masked.get(rr, j), "{name}: masked ({r},{j})");
                }
            }
            let nna = (0..m2.n_cols())
                .map(|j| m2.col(j).iter().filter(|&&v| v == 2).count())
                .sum::<usize>();
            assert_eq!(nna, 786650, "{name}: total NA count");
            checked.push_str(" + NA-masked (first 2000 cols, total NA count)");
        }
    }
    format!("{name}: {checked}")
}

#[test]
fn pipeline_fixtures_exact() {
    let dirs = sim_dirs();
    assert!(dirs.len() >= 7, "fixtures missing: {dirs:?}");
    for d in dirs {
        let msg = check(&d);
        eprintln!("ok {msg}");
    }
}
