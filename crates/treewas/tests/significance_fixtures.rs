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

/// Helper: assert that `|score| > threshold` reproduces the exact `{q <= level}`
/// and `sig_indices` sets, and that `threshold` is finite.
fn assert_threshold_equiv(dat: &[f64], r: &SigResult, level: f64) {
    assert!(
        r.threshold.is_finite(),
        "threshold must be finite (JSON-safe), got {}",
        r.threshold
    );
    let q = r.q_vals.as_ref().expect("q_vals must be Some for BH/BY");
    assert_eq!(q.len(), dat.len());
    let mut from_q: Vec<usize> = (0..dat.len()).filter(|&i| q[i] <= level).collect();
    let mut from_thresh: Vec<usize> = (0..dat.len())
        .filter(|&i| dat[i].abs() > r.threshold)
        .collect();
    let mut from_sig = r.sig_indices.clone();
    from_q.sort_unstable();
    from_thresh.sort_unstable();
    from_sig.sort_unstable();
    assert_eq!(from_sig, from_q, "sig_indices != {{q <= level}}");
    assert_eq!(
        from_thresh, from_q,
        "{{|score| > threshold}} != {{q <= level}} (threshold={})",
        r.threshold
    );
    let sq = r
        .sig_q_vals
        .as_ref()
        .expect("sig_q_vals must be Some for BH/BY");
    assert_eq!(sq.len(), r.sig_indices.len());
    for (&i, &v) in r.sig_indices.iter().zip(sq) {
        assert_eq!(v, q[i]);
    }
}

#[test]
fn bh_and_by_threshold_equivalence_ties_and_nan() {
    use treewas::rstats::{p_adjust_bh, p_adjust_by};
    // 999 null scores uniformly in [0.001, 0.999], so MC p-values are multiples of 1/1000
    let sim: Vec<f64> = (1..=999).map(|i| i as f64 / 1000.0).collect();
    // Observed scores with:
    // - 3 strong hits tied at |score| = 1.0 (both signs), p = 1/1000 = 0.001
    // - 2 moderate hits tied at |score| = 0.995, p = 6/1000 = 0.006
    // - 2 NaN scores (excluded from m)
    // - 3 weak scores (0.5, -0.5, 0.2)
    let dat = [
        -1.0,
        0.5,
        f64::NAN,
        1.0,
        0.995,
        -0.5,
        -0.995,
        f64::NAN,
        1.0,
        0.2,
    ];
    let names: Vec<String> = (0..dat.len()).map(|i| format!("L{i}")).collect();
    // 8 non-NaN loci => m = 8
    for corr in [Correction::Bh, Correction::By] {
        for pvalue in [PValueKind::MonteCarlo, PValueKind::R] {
            for level in [0.005, 0.01, 0.05, 0.5] {
                let r = get_sig_snps(
                    &dat,
                    &sim,
                    &names,
                    &SigOptions {
                        p_value: level,
                        correction: corr,
                        pvalue,
                        ..Default::default()
                    },
                )
                .unwrap();
                assert_threshold_equiv(&dat, &r, level);
                let q = r.q_vals.as_ref().unwrap();
                assert!(q[2].is_nan() && q[7].is_nan());
                // Verify q_vals match p_adjust_* directly with m = 8 (NaNs excluded)
                let expected = match corr {
                    Correction::Bh => p_adjust_bh(&r.p_vals, 8).unwrap(),
                    Correction::By => p_adjust_by(&r.p_vals, 8).unwrap(),
                    _ => unreachable!(),
                };
                for (a, b) in q.iter().zip(&expected) {
                    assert!(same(*a, *b), "{corr:?} {pvalue:?}: {a} vs {b}");
                }
            }
        }
    }

    // Specific numerical check for MonteCarlo at level = 0.01:
    // 3 hits at p = 0.001 (ranks 1..=3): BH q = 8/3 * 0.001 = 0.002667 <= 0.01 (rejected)
    // 2 moderate hits at p = 0.006 (ranks 4..=5): BH q = 8/5 * 0.006 = 0.0096 <= 0.01 (rejected!)
    // BY factor c(8) = 2.717857:
    // 3 hits at p = 0.001: BY q = 2.717857 * 8/3 * 0.001 = 0.007248 <= 0.01 (rejected)
    // 2 moderate hits at p = 0.006: BY q = 2.717857 * 8/5 * 0.006 = 0.02609 > 0.01 (not rejected)
    let r_bh = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.01,
            correction: Correction::Bh,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_bh.sig_indices, vec![0, 3, 8, 4, 6]);
    assert_eq!(r_bh.threshold, 0.5);

    let r_by = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.01,
            correction: Correction::By,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_by.sig_indices, vec![0, 3, 8]);
    assert_eq!(r_by.threshold, 0.995);

    // n_tests = 3 multiplies m (m = 8 * 3 = 24):
    // 3 hits at p = 0.001: BH q = 24/3 * 0.001 = 0.008 <= 0.01
    // 2 moderate hits at p = 0.006: BH q = 24/5 * 0.006 = 0.0288 > 0.01
    let r_bh3 = get_sig_snps(
        &dat,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.01,
            correction: Correction::Bh,
            n_tests: 3,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_bh3.sig_indices, vec![0, 3, 8]);
    assert_threshold_equiv(&dat, &r_bh3, 0.01);
}

#[test]
fn bh_by_edge_cases_none_rejected_and_all_rejected() {
    let sim: Vec<f64> = (1..=100).map(|i| i as f64 / 100.0).collect();
    let names: Vec<String> = (0..4).map(|i| format!("L{i}")).collect();

    // Case A: zero loci rejected (MC floor = 1/101 ≈ 0.0099; with m = 4 and alpha = 0.001, none rejected)
    let dat_none = [1.5, 0.5, 0.2, f64::NAN];
    let r = get_sig_snps(
        &dat_none,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.001,
            correction: Correction::Bh,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(r.sig_indices.is_empty());
    assert_eq!(r.threshold, 1.5);
    assert_threshold_equiv(&dat_none, &r, 0.001);

    // Case B: all non-NaN loci rejected, min_rej > 0
    let dat_all = [2.0, -1.5, f64::NAN, 1.2];
    let r_all = get_sig_snps(
        &dat_all,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.05,
            correction: Correction::Bh,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_all.sig_indices, vec![0, 1, 3]);
    assert_eq!(r_all.threshold, 0.0);
    assert_threshold_equiv(&dat_all, &r_all, 0.05);

    // Case C: all loci rejected including score == 0.0 (R mode with all-zero null => p = 0)
    let zero_sim = vec![0.0; 100];
    let dat_zero = [0.0, 0.5, -0.5, 0.0];
    let r_zero = get_sig_snps(
        &dat_zero,
        &zero_sim,
        &names,
        &SigOptions {
            p_value: 0.01,
            correction: Correction::Bh,
            pvalue: PValueKind::R,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(r_zero.sig_indices.len(), 4);
    assert!(r_zero.threshold < 0.0);
    assert_threshold_equiv(&dat_zero, &r_zero, 0.01);

    // Case D: all observed scores NaN
    let dat_nan = [f64::NAN; 4];
    let r_nan = get_sig_snps(
        &dat_nan,
        &sim,
        &names,
        &SigOptions {
            p_value: 0.01,
            correction: Correction::By,
            pvalue: PValueKind::MonteCarlo,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(r_nan.sig_indices.is_empty());
    assert_eq!(r_nan.threshold, 1.0);
    assert_threshold_equiv(&dat_nan, &r_nan, 0.01);

    // Default Bonf/Fdr/None leave q_vals as None
    for corr in [Correction::Bonferroni, Correction::Fdr, Correction::None] {
        let r_other = get_sig_snps(
            &dat_all,
            &sim,
            &names,
            &SigOptions {
                correction: corr,
                pvalue: PValueKind::MonteCarlo,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(r_other.q_vals.is_none());
        assert!(r_other.sig_q_vals.is_none());
    }
}

#[test]
fn mc_resolution_warnings_cover_bh_and_by() {
    // BH: m = 300, N = 3000, level = 0.01 -> needs at least 10 floor-level loci
    let w_bh = mc_resolution_warning(Correction::Bh, PValueKind::MonteCarlo, 0.01, 300, 3000)
        .expect("should warn");
    assert!(
        w_bh.contains("at least 10") && w_bh.contains("--n-snps-sim"),
        "{w_bh}"
    );
    // BH: N = 30000 -> 1 floor-level locus suffices -> no warning
    assert!(
        mc_resolution_warning(Correction::Bh, PValueKind::MonteCarlo, 0.01, 300, 30000).is_none()
    );

    // BY: m = 300, N = 3000, level = 0.01 -> c(300) ≈ 6.2827, ceil(300 * 6.2827 / (3001 * 0.01)) = 63
    let w_by = mc_resolution_warning(Correction::By, PValueKind::MonteCarlo, 0.01, 300, 3000)
        .expect("should warn");
    assert!(
        w_by.contains("at least 63") && w_by.contains("--n-snps-sim"),
        "{w_by}"
    );
    // BY: N = 200000 -> 1 floor-level locus suffices -> no warning
    assert!(
        mc_resolution_warning(Correction::By, PValueKind::MonteCarlo, 0.01, 300, 200_000).is_none()
    );

    // Too coarse to reject any locus (k_min > m): m = 10, N = 10, level = 0.01 => k_min = 91 > 10
    let w_coarse = mc_resolution_warning(Correction::Bh, PValueKind::MonteCarlo, 0.01, 10, 10)
        .expect("should warn");
    assert!(
        w_coarse.contains("too coarse to reject any locus"),
        "{w_coarse}"
    );

    // R mode and Bonferroni/Fdr/None never emit MC resolution warning
    assert!(mc_resolution_warning(Correction::Bh, PValueKind::R, 0.01, 300, 3000).is_none());
    assert!(
        mc_resolution_warning(
            Correction::Bonferroni,
            PValueKind::MonteCarlo,
            0.01,
            300,
            3000
        )
        .is_none()
    );
    assert!(
        mc_resolution_warning(Correction::Fdr, PValueKind::MonteCarlo, 0.01, 300, 3000).is_none()
    );
    assert!(
        mc_resolution_warning(Correction::None, PValueKind::MonteCarlo, 0.01, 300, 3000).is_none()
    );
}
