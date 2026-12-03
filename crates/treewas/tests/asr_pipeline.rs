//! Ancestral reconstruction vs the golden pipeline fixtures (every dataset
//! and variant): Fitch `n_subs`, `snps_rec`, `phen_rec`, `snps_sim_rec`.

use serde_json::Value;
use std::io::Read;
use std::path::{Path, PathBuf};
use treewas::asr::{
    AsrMethod, AsrOptions, AsrType, Polytomies, PolytomyMode, TieBreak, acctran_snps_opts,
    fitch_n_subs, ml_snps_with_ties, n_subs_distribution, reconstruct_phenotype,
};
use treewas::data::SnpMatrix;
use treewas::rng::RRng;
use treewas::tree::{Order, Tree};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pipeline")
}

fn read_json(dir: &Path, name: &str) -> Option<Value> {
    let p = dir.join(name);
    let gz = dir.join(format!("{name}.gz"));
    let text = if p.exists() {
        std::fs::read_to_string(&p).ok()?
    } else if gz.exists() {
        let mut s = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&gz).ok()?)
            .read_to_string(&mut s)
            .ok()?;
        s
    } else {
        return None;
    };
    Some(serde_json::from_str(&text).unwrap())
}

fn num(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::String(s) if s == "NA" || s == "NaN" => f64::NAN,
        Value::Null => f64::NAN,
        _ => panic!("{v}"),
    }
}

fn nums(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(num).collect()
}

fn strs(v: &Value) -> Vec<String> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().to_string())
        .collect()
}

fn tree_of(t: &Value, order: Order) -> Tree {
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
    let tips = strs(&t["tip_label"]);
    let labels = t.get("node_label").filter(|v| v.is_array()).map(strs);
    Tree::new(
        tips.len(),
        edge,
        nums(&t["edge_length"]),
        tips,
        labels,
        None,
        order,
    )
    .unwrap()
}

/// 0/1/NA matrix (columns = loci), or fractional values (`Err` with data).
struct Tsv {
    rows: Vec<String>,
    cols: Vec<String>,
    /// column-major
    vals: Vec<f64>,
}

fn read_tsv(path: &Path) -> Option<Tsv> {
    if !path.exists() {
        return None;
    }
    let mut text = String::new();
    let f = std::fs::File::open(path).ok()?;
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::GzDecoder::new(f)
            .read_to_string(&mut text)
            .ok()?;
    } else {
        std::io::BufReader::new(f).read_to_string(&mut text).ok()?;
    }
    let mut lines = text.lines();
    let cols: Vec<String> = lines
        .next()?
        .split('\t')
        .skip(1)
        .map(String::from)
        .collect();
    let mut rows = Vec::new();
    let mut rm: Vec<Vec<f64>> = Vec::new();
    for l in lines.filter(|l| !l.is_empty()) {
        let mut it = l.split('\t');
        rows.push(it.next().unwrap().to_string());
        rm.push(
            it.map(|c| {
                if c == "NA" {
                    f64::NAN
                } else {
                    c.parse().unwrap()
                }
            })
            .collect(),
        );
    }
    let (nr, nc) = (rows.len(), cols.len());
    let mut vals = vec![0.0; nr * nc];
    for i in 0..nr {
        for j in 0..nc {
            vals[j * nr + i] = rm[i][j];
        }
    }
    Some(Tsv { rows, cols, vals })
}

fn snp_matrix(t: &Tsv) -> SnpMatrix {
    let data: Vec<u8> = t
        .vals
        .iter()
        .map(|&v| if v.is_nan() { 2 } else { v as u8 })
        .collect();
    SnpMatrix::new(t.rows.clone(), t.cols.clone(), data).unwrap()
}

struct Case {
    name: String,
    dir: PathBuf,
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    let mut names: Vec<_> = std::fs::read_dir(root())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .filter(|n| !n.starts_with('_'))
        .collect();
    names.sort();
    for n in names {
        let d = root().join(&n);
        out.push(Case {
            name: n.clone(),
            dir: d.clone(),
        });
        let vd = d.join("variants");
        if vd.exists() {
            let mut vs: Vec<_> = std::fs::read_dir(&vd)
                .unwrap()
                .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
                .collect();
            vs.sort();
            for v in vs {
                out.push(Case {
                    name: format!("{n}/{v}"),
                    dir: vd.join(v),
                });
            }
        }
    }
    // cases where upstream R failed (error.json) or that have no reconstructions
    out.retain(|c| {
        c.dir.join("tree.json").exists()
            && (c.dir.join("snps_rec.tsv.gz").exists()
                || c.dir.join("snps_rec_unique.tsv.gz").exists())
    });
    out
}

/// `(in_type, in_method)` of the snps/phen asr calls recorded in meta.json.
fn asr_call(meta: &Value, i: usize) -> (AsrType, AsrMethod) {
    let c = &meta["asr_calls"][i];
    let ty = if c["in_type"].as_str().unwrap().eq_ignore_ascii_case("ml") {
        AsrType::Ml
    } else {
        AsrType::Parsimony
    };
    let m = if c["in_method"].as_str().unwrap() == "continuous" {
        AsrMethod::Continuous
    } else {
        AsrMethod::Discrete
    };
    (ty, m)
}

fn same(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || (a - b).abs() < 1e-12
}

fn gather_trees(dir: &Path) -> Vec<(&'static str, Tree)> {
    let mut v = vec![(
        "tree.json",
        tree_of(&read_json(dir, "tree.json").unwrap(), Order::Pruningwise),
    )];
    // the tree as treeWAS hands it to asr (different edge order), which must
    // be re-ordered internally to the same result
    if let Some(st) = read_json(dir, "tree_stages.json") {
        let f = &st["final"];
        let order = match f["order_attr"].as_str() {
            Some("cladewise") => Order::Cladewise,
            Some("postorder") => Order::Postorder,
            Some("pruningwise") => Order::Pruningwise,
            _ => Order::Unspecified,
        };
        v.push(("tree_stages.final", tree_of(f, order)));
    }
    v
}

#[test]
fn fitch_n_subs_matches_fixtures() {
    for c in cases() {
        let Some(ns) = read_json(&c.dir, "n_subs.json") else {
            continue;
        };
        let Some(snps) = read_tsv(&c.dir.join("snps_clean.tsv.gz")) else {
            continue;
        };
        let snps = snp_matrix(&snps);
        let want: Vec<u32> = nums(&ns["fitch_per_locus"])
            .iter()
            .map(|&x| x as u32)
            .collect();
        let tree = tree_of(&read_json(&c.dir, "tree.json").unwrap(), Order::Pruningwise);
        let binary = treewas::asr::parsimony::is_binary(&tree);
        let got = fitch_n_subs(&snps, &tree, Polytomies::Exact).unwrap();
        if binary {
            assert_eq!(got, want, "{}: fitch (exact)", c.name);
            if ns["n_subs_equals_tabulated_fitch"].as_bool() == Some(true) {
                let d = n_subs_distribution(&got).unwrap();
                let w: Vec<u64> = nums(&ns["n_subs_passed_to_snp_sim"])
                    .iter()
                    .map(|&x| x as u64)
                    .collect();
                assert_eq!(d, w, "{}: n.subs distribution", c.name);
            }
        } else {
            // R: random multi2di, reproducible only with the generator's
            // set.seed(2024); the exact n-ary score is an upper bound of R's
            let mut rng = RRng::new(2024);
            let strict = fitch_n_subs(&snps, &tree, Polytomies::RRandom(&mut rng));
            let diff_exact = got.iter().zip(&want).filter(|(a, b)| a != b).count();
            let up = got.iter().zip(&want).all(|(a, b)| b <= a);
            eprintln!(
                "{}: exact differs from R in {diff_exact}/{} loci (R <= exact: {up})",
                c.name,
                want.len()
            );
            match strict {
                Ok(s) => {
                    let d = s.iter().zip(&want).filter(|(a, b)| a != b).count();
                    eprintln!("{}: strict multi2di(seed 2024) differs in {d} loci", c.name);
                    // only the default run was executed right after set.seed(2024)
                    if !c.name.contains('/') {
                        assert_eq!(s, want, "{}: strict-R fitch with set.seed(2024)", c.name);
                    }
                }
                Err(e) => eprintln!("{}: strict multi2di unavailable: {e}", c.name),
            }
        }
    }
}

fn compare_rec(
    name: &str,
    what: &str,
    got: &treewas::asr::RecMatrix,
    want: &Tsv,
    skip: Option<&[bool]>,
) {
    assert_eq!(got.n_nodes, want.rows.len(), "{name} {what}: rows");
    assert_eq!(got.n_cols, want.cols.len(), "{name} {what}: cols");
    let mut bad = 0usize;
    let mut first = None;
    for j in 0..got.n_cols {
        for i in 0..got.n_nodes {
            let k = j * got.n_nodes + i;
            if skip.is_some_and(|s| s[k]) {
                continue;
            }
            if !same(got.data[k], want.vals[k]) {
                bad += 1;
                if first.is_none() {
                    first = Some((i, j, got.data[k], want.vals[k]));
                }
            }
        }
    }
    assert_eq!(
        bad, 0,
        "{name} {what}: mismatching cells, first (node, locus, got, want) = {first:?}"
    );
}

#[test]
fn snps_reconstruction_matches_fixtures() {
    for c in cases() {
        let Some(meta) = read_json(&c.dir, "meta.json") else {
            continue;
        };
        let Some(snps_t) = read_tsv(&c.dir.join("snps_clean.tsv.gz")) else {
            continue;
        };
        let snps = snp_matrix(&snps_t);
        let (ty, _) = asr_call(&meta, 1);
        let binary = treewas::asr::parsimony::is_binary(&tree_of(
            &read_json(&c.dir, "tree.json").unwrap(),
            Order::Pruningwise,
        ));
        // expected reconstruction (all columns, or unique patterns expanded)
        let want = if let Some(w) = read_tsv(&c.dir.join("snps_rec.tsv.gz")) {
            Some(w)
        } else if let Some(u) = read_tsv(&c.dir.join("snps_rec_unique.tsv.gz")) {
            let idx: Vec<usize> = read_json(&c.dir, "snps_index.json").unwrap()["snps_index"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_u64().unwrap() as usize - 1)
                .collect();
            let nr = u.rows.len();
            let mut vals = Vec::with_capacity(nr * idx.len());
            for &i in &idx {
                vals.extend_from_slice(&u.vals[i * nr..(i + 1) * nr]);
            }
            Some(Tsv {
                rows: u.rows.clone(),
                cols: snps_t.cols.clone(),
                vals,
            })
        } else {
            None
        };
        let Some(want) = want else { continue };
        for (tn, tree) in gather_trees(&c.dir) {
            match ty {
                AsrType::Parsimony => {
                    let mode = if binary {
                        PolytomyMode::Exact
                    } else {
                        PolytomyMode::StrictR
                    };
                    let got = acctran_snps_opts(&snps, &tree, mode, false).unwrap();
                    compare_rec(
                        &c.name,
                        &format!("ACCTRAN ({tn}, {mode:?})"),
                        &got,
                        &want,
                        None,
                    );
                    if binary {
                        let got =
                            acctran_snps_opts(&snps, &tree, PolytomyMode::StrictR, false).unwrap();
                        compare_rec(
                            &c.name,
                            &format!("ACCTRAN strict ({tn})"),
                            &got,
                            &want,
                            None,
                        );
                    }
                }
                AsrType::Ml => {
                    let (got, tied) = ml_snps_with_ties(&snps, &tree, TieBreak::First).unwrap();
                    let n_tied = tied.iter().filter(|&&t| t).count();
                    eprintln!("{} ML snps ({tn}): {n_tied} tie cells", c.name);
                    compare_rec(&c.name, &format!("ML ({tn})"), &got, &want, Some(&tied));
                }
            }
        }
        // simulated matrix
        let sim_dir = c.dir.join("sim");
        let (Some(sim), Some(sim_rec)) = (
            read_tsv(&sim_dir.join("snps_sim.tsv.gz")),
            read_tsv(&sim_dir.join("snps_sim_rec.tsv.gz")),
        ) else {
            continue;
        };
        let simm = snp_matrix(&sim);
        let sty = {
            let n = meta["asr_calls"].as_array().unwrap().len();
            asr_call(&meta, n - 1).0
        };
        let tree = tree_of(&read_json(&c.dir, "tree.json").unwrap(), Order::Pruningwise);
        match sty {
            AsrType::Parsimony => {
                let mode = if binary {
                    PolytomyMode::Exact
                } else {
                    PolytomyMode::StrictR
                };
                // snp.sim returns a logical matrix: fractional -> TRUE
                let got = acctran_snps_opts(&simm, &tree, mode, true).unwrap();
                compare_rec(&c.name, "ACCTRAN sim", &got, &sim_rec, None);
            }
            AsrType::Ml => {
                let (got, tied) = ml_snps_with_ties(&simm, &tree, TieBreak::First).unwrap();
                let n_tied = tied.iter().filter(|&&t| t).count();
                eprintln!("{} ML sim: {n_tied} tie cells", c.name);
                compare_rec(&c.name, "ML sim", &got, &sim_rec, Some(&tied));
            }
        }
    }
}

#[test]
fn phenotype_reconstruction_matches_fixtures() {
    for c in cases() {
        let Some(meta) = read_json(&c.dir, "meta.json") else {
            continue;
        };
        let Some(pc) = read_json(&c.dir, "phen_clean.json") else {
            continue;
        };
        let Some(pr) = read_json(&c.dir, "phen_rec.json") else {
            continue;
        };
        let tree = tree_of(&read_json(&c.dir, "tree.json").unwrap(), Order::Pruningwise);
        let values = nums(&pc["values"]);
        assert_eq!(strs(&pc["names"]), tree.tip_label, "{}", c.name);
        let want = nums(&pr["values"]);
        let (ty, method) = asr_call(&meta, 0);
        let binary = treewas::asr::parsimony::is_binary(&tree);
        let mode = if binary {
            PolytomyMode::Exact
        } else {
            PolytomyMode::StrictR
        };
        // R: phen reconstruction runs right after set.seed(2024)
        let mut rng = RRng::new(2024);
        let opts = AsrOptions {
            polytomies: mode,
            tie: TieBreak::Random(&mut rng),
        };
        let got = reconstruct_phenotype(&values, &tree, ty, method, opts).unwrap();
        assert_eq!(got.values.len(), want.len(), "{}", c.name);
        let tol =
            if matches!(got.used_method, AsrMethod::Continuous) && got.used_type == AsrType::Ml {
                1e-9
            } else {
                1e-12
            };
        for (i, (g, w)) in got.values.iter().zip(&want).enumerate() {
            let ok = (g.is_nan() && w.is_nan()) || (g - w).abs() <= tol * w.abs().max(1.0);
            assert!(
                ok,
                "{}: phen node {i}: {g} vs {w} (used {:?}/{:?})",
                c.name, got.used_type, got.used_method
            );
        }
        let fin = &meta["asr_calls"][0];
        let want_ty = fin["final_type"].as_str().unwrap().to_lowercase();
        assert_eq!(
            match got.used_type {
                AsrType::Parsimony => "parsimony",
                AsrType::Ml => "ml",
            },
            want_ty,
            "{}: final type",
            c.name
        );
        assert_eq!(
            matches!(got.used_method, AsrMethod::Continuous),
            fin["final_method"].as_str().unwrap() == "continuous",
            "{}: final method",
            c.name
        );
    }
}
