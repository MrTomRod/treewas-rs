//! `get.sig.snps` and the per-test result table against the R pipeline fixtures.

mod common;

use common::*;
use serde_json::Value;
use treewas::scores::Test;
use treewas::significance::*;

fn same(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits() || (a == 0.0 && b == 0.0)
}

fn check_vec(what: &str, got: &[f64], want: &[f64], tol: f64) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (k, (&g, &w)) in got.iter().zip(want).enumerate() {
        let ok = same(g, w) || (tol > 0.0 && ((g - w) / w).abs() <= tol);
        assert!(ok, "{what} #{k}: {g:e} vs {w:e}");
    }
}

fn opts(correct: &str, by: &str) -> SigOptions {
    SigOptions {
        correction: match correct {
            "bonf" => Correction::Bonferroni,
            "fdr" => Correction::Fdr,
            _ => Correction::None,
        },
        by: if by == "density" {
            By::Density
        } else {
            By::Count
        },
        ..SigOptions::default()
    }
}

/// Compare one `get.sig.snps` result against R's.
#[allow(clippy::too_many_arguments)]
fn check_result(
    what: &str,
    r: &SigResult,
    thresh: f64,
    sig_1based: &[usize],
    names: &[String],
    corrs: &[f64],
    pvals: &[f64],
    tol_thresh: f64,
) {
    if tol_thresh == 0.0 {
        assert!(
            same(r.threshold, thresh),
            "{what}: threshold {:e} vs {:e}",
            r.threshold,
            thresh
        );
    } else {
        assert!(
            ((r.threshold - thresh) / thresh).abs() <= tol_thresh,
            "{what}: threshold {:e} vs {:e}",
            r.threshold,
            thresh
        );
    }
    let got: Vec<usize> = r.sig_indices.iter().map(|i| i + 1).collect();
    assert_eq!(got, sig_1based, "{what}: significant loci (order matters)");
    assert_eq!(r.sig_names, names, "{what}: names");
    check_vec(&format!("{what} sig_corrs"), &r.sig_corrs, corrs, 0.0);
    check_vec(&format!("{what} sig_p_vals"), &r.sig_p_vals, pvals, 0.0);
}

#[test]
fn default_significance_matches_r() {
    let mut n_checked = 0;
    let mut n_sig_total = 0;
    for f in all_fixtures() {
        let sc = read_json(&f.dir, "scores.json").unwrap();
        let sig = read_json(&f.dir, "sig.json").unwrap();
        let loci = strs(&sc["loci"]);
        for t in Test::ALL {
            let cd = nums(&sc[t.name()]["corr_dat"]);
            let cs = nums(&sc[t.name()]["corr_sim"]);
            let r = get_sig_snps(&cd, &cs, &loci, &SigOptions::default()).unwrap();
            let e = &sig[t.name()];
            let what = format!("{} {}", f.name, t.name());
            let tbl = &e["sig_snps"]["table"];
            let (idx, names, corrs, pv): (Vec<usize>, Vec<String>, Vec<f64>, Vec<f64>) =
                if tbl.is_array() {
                    let rows = tbl.as_array().unwrap();
                    (
                        rows.iter()
                            .map(|r| r["SNP.locus"].as_u64().unwrap() as usize)
                            .collect(),
                        strs(&e["sig_snps"]["names"]),
                        rows.iter().map(|r| num(&r["score"])).collect(),
                        rows.iter().map(|r| num(&r["p.value"])).collect(),
                    )
                } else {
                    (vec![], vec![], vec![], vec![])
                };
            check_result(
                &what,
                &r,
                num(&e["sig_thresh"]),
                &idx,
                &names,
                &corrs,
                &pv,
                0.0,
            );
            check_vec(
                &format!("{what} p_vals"),
                &r.p_vals,
                &nums(&e["p_vals"]),
                0.0,
            );
            assert!(
                same(r.min_p, num(&e["min_p_value"])),
                "{what}: min_p {} vs {}",
                r.min_p,
                num(&e["min_p_value"])
            );
            n_checked += 1;
            n_sig_total += idx.len();
            // result table incl. contingency columns
            if !idx.is_empty() {
                check_table(&f, &what, &r, tbl);
            } else {
                assert!(r.table(SigExtra::None).is_none());
            }
        }
    }
    eprintln!(
        "default significance: {n_checked} test results checked, {n_sig_total} significant loci"
    );
    assert!(n_checked >= 24);
}

fn check_table(f: &Fixture, what: &str, r: &SigResult, tbl: &Value) {
    let rows = tbl.as_array().unwrap();
    let pc = read_json(&f.dir, "phen_clean.json").unwrap();
    let t;
    if f.categorical {
        let labels = strs(&pc["levels_sorted"]);
        let to_idx = |v: &Value| -> Option<usize> {
            if v.is_null() {
                None
            } else {
                let k = v
                    .as_str()
                    .map(String::from)
                    .unwrap_or_else(|| v.to_string());
                labels.iter().position(|l| *l == k)
            }
        };
        // (a) R's literal behaviour: `phen <- phen.input` pairs the INPUT-order
        // phenotype with the tree-ordered genotype rows (an R bug when the orders differ).
        let ds = f.name.split('/').next().unwrap();
        let ptsv = std::fs::read_to_string(
            fixtures_root()
                .canonicalize()
                .unwrap()
                .ancestors()
                .nth(5)
                .unwrap()
                .join(format!("validation/datasets/{ds}/phen.tsv")),
        )
        .unwrap();
        let input_order: Vec<Option<usize>> = ptsv
            .lines()
            .skip(1)
            .map(|l| {
                labels
                    .iter()
                    .position(|x| x == l.split('\t').nth(1).unwrap())
            })
            .collect();
        assert_eq!(input_order.len(), f.snps.n_rows());
        let t_r = r
            .table_categorical(&f.snps, &input_order, &labels)
            .unwrap()
            .unwrap();
        let SigExtra::Categorical(cc) = &t_r.extra else {
            panic!()
        };
        for (i, row) in rows.iter().enumerate() {
            for (c, col) in cc.columns.iter().enumerate() {
                assert_eq!(
                    row[col].as_u64().unwrap() as u32,
                    cc.rows[i][c],
                    "{what} row {i} {col}"
                );
            }
        }
        // (b) the fixed version: the phenotype aligned with the genotype rows
        let aligned: Vec<Option<usize>> = pc["input_values"]
            .as_array()
            .unwrap()
            .iter()
            .map(to_idx)
            .collect();
        t = r
            .table_categorical(&f.snps, &aligned, &labels)
            .unwrap()
            .unwrap();
        let SigExtra::Categorical(ca) = &t.extra else {
            panic!()
        };
        for (i, &j) in r.sig_indices.iter().enumerate() {
            let mut want = vec![0u32; 2 * labels.len()];
            for (k, &g) in f.snps.col(j).iter().enumerate() {
                if let (true, Some(l)) = (g < 2, aligned[k]) {
                    want[2 * l + g as usize] += 1;
                }
            }
            assert_eq!(ca.rows[i], want, "{what} aligned row {i}");
        }
    } else if rows[0].get("G1P1").is_some() {
        let ph = &f.phen;
        t = r.table_binary(&f.snps, ph).unwrap().unwrap();
        let SigExtra::Binary(bc) = &t.extra else {
            panic!()
        };
        for (i, row) in rows.iter().enumerate() {
            let g = |k: &str| row[k].as_u64().unwrap() as u32;
            assert_eq!(
                (g("G1P1"), g("G0P0"), g("G1P0"), g("G0P1")),
                (bc[i].g1p1, bc[i].g0p0, bc[i].g1p0, bc[i].g0p1),
                "{what} row {i}"
            );
        }
    } else {
        t = r.table(SigExtra::None).unwrap();
    }
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(t.locus[i], row["SNP.locus"].as_u64().unwrap() as usize);
        assert!(same(t.p_value[i], num(&row["p.value"])));
        assert!(same(t.score[i], num(&row["score"])));
    }
}

#[test]
fn p_value_correction_combinations_match_r() {
    let mut n = 0;
    for f in all_fixtures() {
        let Some(combos) = read_json(&f.dir, "sig_combos.json") else {
            continue;
        };
        let sc = read_json(&f.dir, "scores.json").unwrap();
        let loci = strs(&sc["loci"]);
        for t in Test::ALL {
            let cd = nums(&sc[t.name()]["corr_dat"]);
            let cs = nums(&sc[t.name()]["corr_sim"]);
            for (key, e) in combos[t.name()].as_object().unwrap() {
                let what = format!("{} {} {key}", f.name, t.name());
                if e.get("error").is_some() {
                    // R errors: we must not silently succeed with NaN-free input
                    eprintln!("{what}: R error {:?}", e["error"]);
                    continue;
                }
                let (c, b) = key.split_once('/').unwrap();
                let r = get_sig_snps(&cd, &cs, &loci, &opts(c, b)).unwrap();
                let tol = if b == "density" { 1e-12 } else { 0.0 };
                check_result(
                    &what,
                    &r,
                    num(&e["sig_thresh"]),
                    &usizes(&e["sig_snps"]),
                    &if e["sig_snps_names"].is_null() {
                        vec![]
                    } else {
                        strs(&e["sig_snps_names"])
                    },
                    &nums(&e["sig_corrs"]),
                    &nums(&e["sig_p_vals"]),
                    tol,
                );
                if e["p_vals_equal_default"].as_bool() == Some(true) {
                    let d = get_sig_snps(&cd, &cs, &loci, &SigOptions::default()).unwrap();
                    check_vec(&format!("{what} p_vals"), &r.p_vals, &d.p_vals, 0.0);
                }
                n += 1;
            }
        }
    }
    eprintln!("{n} p-value correction combinations checked");
    assert!(n >= 60);
}

#[test]
fn fdr_intermediates_match_r() {
    use treewas::rstats::{Ecdf, p_adjust_bh};
    let mut n = 0;
    for f in all_fixtures() {
        let Some(combos) = read_json(&f.dir, "sig_combos.json") else {
            continue;
        };
        let sc = read_json(&f.dir, "scores.json").unwrap();
        for t in Test::ALL {
            let e = &combos[t.name()]["fdr/count"];
            let Some(fi) = e.get("fdr_intermediate") else {
                continue;
            };
            if fi["p_sim_sorted_desc"].is_null() {
                continue;
            }
            let cs: Vec<f64> = nums(&sc[t.name()]["corr_sim"])
                .iter()
                .map(|v| v.abs())
                .collect();
            let ec = Ecdf::new(&cs).unwrap();
            let mut p = ec.at_sample_points();
            p.reverse();
            check_vec(
                "p_sim_sorted_desc",
                &p,
                &nums(&fi["p_sim_sorted_desc"]),
                0.0,
            );
            let adj = p_adjust_bh(&p, p.len()).unwrap();
            check_vec("p_fdr", &adj, &nums(&fi["p_fdr"]), 0.0);
            n += 1;
        }
    }
    assert!(n >= 3);
}

#[test]
fn nan_handling() {
    let names: Vec<String> = (0..4).map(|i| format!("L{i}")).collect();
    let dat = [0.9, f64::NAN, -0.8, 0.1];
    let sim = [0.1, 0.2, f64::NAN, 0.3, 0.05, 0.4];
    let r = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.5,
            correction: Correction::None,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r.n_nan_sim, 1);
    assert_eq!(r.n_nan_dat, 1);
    assert!(r.p_vals[1].is_nan());
    assert_eq!(r.sig_indices, vec![0, 2]);
    assert!((r.min_p - 0.2).abs() < 1e-15);
    let e = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            nan_policy: NanPolicy::Error,
            ..Default::default()
        },
    );
    assert!(e.is_err());
}

#[test]
fn ties_keep_locus_order() {
    let names: Vec<String> = (0..5).map(|i| format!("L{i}")).collect();
    let dat = [0.5, -0.9, 0.9, 0.7, -0.9];
    let sim: Vec<f64> = (0..100).map(|i| i as f64 / 1000.0).collect();
    let r = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            correction: Correction::None,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r.sig_indices, vec![1, 2, 4, 3, 0]);
}
