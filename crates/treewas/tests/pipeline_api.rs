//! API-level behaviour of `treewas::pipeline` (options, errors, in-memory input).

use std::path::{Path, PathBuf};
use treewas::data::{Phenotype, SnpMatrix};
use treewas::io::*;
use treewas::pipeline::*;
use treewas::scores::Test;
use treewas::tree::Tree;

fn dir(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/datasets")
        .join(name)
}

fn load(name: &str) -> (SnpMatrix, Phenotype, Tree) {
    let d = dir(name);
    (
        read_snp_matrix(d.join("snps.tsv"), &SnpReadOptions::default()).unwrap(),
        read_phenotype(d.join("phen.tsv"), &PhenotypeReadOptions::default()).unwrap(),
        read_tree(d.join("tree.nwk")).unwrap(),
    )
}

fn opts() -> TreeWasOptions {
    TreeWasOptions {
        mode: Mode::ReferenceR,
        seed: Some(1),
        ..Default::default()
    }
}

#[test]
fn single_terminal_test_needs_no_reconstruction() {
    let (s, p, t) = load("small_binary");
    let o = TreeWasOptions {
        tests: vec![Test::Terminal],
        ..opts()
    };
    let r = treewas(s, p, t, &o).unwrap();
    assert_eq!(r.tests.len(), 1);
    assert!(r.phen_rec.is_none());
    assert_eq!(r.tests[0].corr_dat.len(), 300);
    assert_eq!(r.tests[0].corr_sim.len(), 3000);
    assert!(r.timings.total > 0.0);
}

#[test]
fn same_seed_same_result_and_thread_count_does_not_matter() {
    let (s, p, t) = load("small_binary");
    let a = treewas(s.clone(), p.clone(), t.clone(), &opts()).unwrap();
    let o = TreeWasOptions {
        threads: Some(1),
        ..opts()
    };
    let b = treewas(s, p, t, &o).unwrap();
    for (x, y) in a.tests.iter().zip(&b.tests) {
        assert_eq!(x.corr_sim, y.corr_sim);
        assert_eq!(x.threshold, y.threshold);
    }
    assert_eq!(a.combined, b.combined);
}

#[test]
fn fixed_ambiguity_rule_differs_from_strict_r_only_in_reconstruction_scores() {
    let (s, p, t) = load("small_na");
    let fixed = treewas(s.clone(), p.clone(), t.clone(), &opts()).unwrap();
    let o = TreeWasOptions {
        mode: Mode::UpstreamR,
        ..opts()
    };
    let strict = treewas(s, p, t, &o).unwrap();
    // terminal scores do not use reconstructions
    assert_eq!(fixed.tests[0].corr_dat, strict.tests[0].corr_dat);
    assert_eq!(fixed.tests[0].corr_sim, strict.tests[0].corr_sim);
    // with missing data the node values of real and simulated loci differ
    assert!((1..3).any(|k| fixed.tests[k].corr_dat != strict.tests[k].corr_dat));
    assert!((1..3).any(|k| fixed.tests[k].corr_sim != strict.tests[k].corr_sim));
}

#[test]
fn without_missing_data_only_simulated_loci_change() {
    // no NA: real loci are identical under both rules (state sets {0,1} give
    // 1/2 either way); simulated loci keep 1/2 where upstream coerces to 1
    let (s, p, t) = load("small_binary");
    let fixed = treewas(s.clone(), p.clone(), t.clone(), &opts()).unwrap();
    let strict = treewas(
        s,
        p,
        t,
        &TreeWasOptions {
            mode: Mode::UpstreamR,
            ..opts()
        },
    )
    .unwrap();
    for k in 0..3 {
        assert_eq!(fixed.tests[k].corr_dat, strict.tests[k].corr_dat);
    }
    assert!(fixed.tests[1].corr_sim != strict.tests[1].corr_sim);
}

#[test]
fn mismatching_labels_are_reported() {
    let (s, p, t) = load("small_binary");
    let mut names: Vec<String> = s.row_names().to_vec();
    names[0] = "nobody".into();
    let s2 = SnpMatrix::new(names, s.col_names().to_vec(), s.as_slice().to_vec()).unwrap();
    let e = treewas(s2, p, t, &opts()).unwrap_err().to_string();
    assert!(e.contains("nobody") || e.contains("absent"), "{e}");
}

#[test]
fn explicit_n_snps_sim_is_rescaled_like_r() {
    let (s, p, t) = load("small_na");
    // 300 input loci, 295 after cleaning; 3000 = 10 x input -> 2950
    let o = TreeWasOptions {
        n_snps_sim: Some(3000),
        ..opts()
    };
    let r = treewas(s.clone(), p.clone(), t.clone(), &o).unwrap();
    assert_eq!(r.n_snps_sim, 2950);
    assert!(r.notices.iter().any(|n| n.contains("n.snps.sim")));
    // not a multiple -> kept
    let o = TreeWasOptions {
        n_snps_sim: Some(1234),
        ..opts()
    };
    assert_eq!(treewas(s, p, t, &o).unwrap().n_snps_sim, 1234);
}

#[test]
fn na_rm_false_keeps_sparse_loci_but_drops_all_na_loci() {
    let (s, p, t) = load("small_na");
    let o = TreeWasOptions {
        na_rm: false,
        ..opts()
    };
    let r = treewas(s, p, t, &o).unwrap();
    assert_eq!(r.removed_loci.len(), 1);
    assert_eq!(r.removed_loci[0].reason, "all_na");
    assert_eq!(r.snps.n_cols(), 299);
}

#[test]
fn combined_table_lists_significant_loci() {
    let (s, p, t) = load("small_binary");
    let r = treewas(s, p, t, &opts()).unwrap();
    let tab = r.combined_table().unwrap();
    assert_eq!(tab.names.len(), r.combined.len());
    assert!(tab.counts.is_some());
    assert!(tab.locus.windows(2).all(|w| w[0] < w[1]));
    // every combined locus is significant in at least one test
    for i in 0..tab.names.len() {
        assert!(tab.score.iter().take(3).any(|s| !s[i].is_nan()));
    }
}

#[test]
fn degenerate_inputs_are_errors_not_panics() {
    let (s, _, t) = load("small_binary");
    // constant phenotype
    let names = s.row_names().to_vec();
    let p = Phenotype::from_numeric(names.clone(), vec![1.0; names.len()]).unwrap();
    assert!(treewas(s.clone(), p, t.clone(), &opts()).is_err());
    // no test
    let (s2, p2, t2) = load("small_binary");
    let o = TreeWasOptions {
        tests: vec![],
        ..opts()
    };
    assert!(treewas(s2, p2, t2, &o).is_err());
}

#[test]
fn chunked_ml_reconstruction_equals_one_shot_reconstruction() {
    // 20000 simulated loci on a 59-node tree = 3 chunks; the data contain NAs
    // (third state), so the chunk-independent state set matters
    let (s, p, t) = load("small_na");
    let o = TreeWasOptions {
        n_snps_sim: Some(20000),
        snps_reconstruction: treewas::asr::AsrType::Ml,
        snps_sim_reconstruction: treewas::asr::AsrType::Ml,
        keep_simulated: true,
        keep_reconstruction: true,
        ..opts()
    };
    let r = treewas(s, p, t, &o).unwrap();
    assert_eq!(r.n_snps_sim, 20000);
    let sim = r.snps_sim.as_ref().unwrap();
    let want = treewas::asr::ml_snps(sim, &r.tree, treewas::asr::TieBreak::First).unwrap();
    let got = r.snps_sim_rec.as_ref().unwrap();
    assert_eq!(got.data.len(), want.data.len());
    for (a, b) in got.data.iter().zip(&want.data) {
        assert!((a.is_nan() && b.is_nan()) || a == b);
    }
    let want = treewas::asr::ml_snps(&r.snps, &r.tree, treewas::asr::TieBreak::First).unwrap();
    let got = r.snps_rec.as_ref().unwrap();
    for (a, b) in got.data.iter().zip(&want.data) {
        assert!((a.is_nan() && b.is_nan()) || a == b);
    }
}

#[test]
fn native_results_do_not_depend_on_the_thread_count() {
    let (s, p, t) = load("small_na");
    let o = |threads| TreeWasOptions {
        mode: Mode::Native,
        seed: Some(99),
        threads: Some(threads),
        ..Default::default()
    };
    let a = treewas(s.clone(), p.clone(), t.clone(), &o(1)).unwrap();
    let b = treewas(s, p, t, &o(7)).unwrap();
    for (x, y) in a.tests.iter().zip(&b.tests) {
        assert_eq!(x.corr_sim, y.corr_sim);
        assert_eq!(x.p_vals, y.p_vals);
        assert_eq!(x.threshold, y.threshold);
    }
    assert_eq!(a.seed, 99);
}

#[test]
fn r_modes_need_an_i32_seed_native_takes_any_u64() {
    let (s, p, t) = load("small_binary");
    let big = 1u64 << 40;
    let r = TreeWasOptions {
        mode: Mode::ReferenceR,
        seed: Some(big),
        ..Default::default()
    };
    assert!(treewas(s.clone(), p.clone(), t.clone(), &r).is_err());
    let n = TreeWasOptions {
        seed: Some(big),
        tests: vec![Test::Terminal],
        ..Default::default()
    };
    assert_eq!(treewas(s, p, t, &n).unwrap().seed, big);
}

#[test]
fn monte_carlo_p_values_never_zero_and_ties_use_a_tolerance() {
    use treewas::significance::{PValueKind, SigOptions, get_sig_snps};
    // null scores with a tie that differs in the last bits
    let sim: Vec<f64> = (0..200)
        .map(|i| {
            if i < 10 {
                0.5 + (i as f64) * 1e-16
            } else {
                (i % 50) as f64 / 100.0
            }
        })
        .collect();
    let dat = [0.5, 0.9, 0.25];
    let names: Vec<String> = ["a", "b", "c"].iter().map(|s| s.to_string()).collect();
    let mc = SigOptions {
        pvalue: PValueKind::MonteCarlo,
        p_value: 0.5,
        ..Default::default()
    };
    let r = get_sig_snps(&dat, &sim, &names, &mc).unwrap();
    // 0.5 ties with the 10 near-0.5 values (all counted, whatever their last bit) plus the
    // genuinely larger ones
    let ge = sim.iter().filter(|&&v| v >= 0.5 - 1e-10 * 0.5).count();
    assert!((r.p_vals[0] - (1 + ge) as f64 / 201.0).abs() < 1e-15);
    assert!(
        r.p_vals[1] > 0.0 && (r.p_vals[1] - 1.0 / 201.0).abs() < 1e-15,
        "{:?}",
        r.p_vals
    );
    assert_eq!(r.min_p, 1.0 / 201.0);
    // R's definition can report exactly 0
    let rr = get_sig_snps(&dat, &sim, &names, &SigOptions::default()).unwrap();
    assert_eq!(rr.p_vals[1], 0.0);
}

#[test]
fn bh_and_by_pipeline_and_r_mode_notice() {
    let (s, p, t) = load("small_binary");
    // Native BH with n_snps_sim = 10000: floor = 1/10001; 5 planted loci give q = 300/5 / 10001 ≈ 0.006 <= 0.01
    let r_bh = treewas(
        s.clone(),
        p.clone(),
        t.clone(),
        &TreeWasOptions {
            mode: Mode::Native,
            seed: Some(1),
            p_value_correct: Correction::Bh,
            n_snps_sim: Some(10_000),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        r_bh.combined,
        vec!["L0034", "L0113", "L0144", "L0184", "L0250"]
    );
    for tr in &r_bh.tests {
        let q = tr.q_vals.as_ref().expect("q_vals present for BH");
        assert_eq!(q.len(), 300);
        for (i, &score) in tr.corr_dat.iter().enumerate() {
            assert_eq!(score.abs() > tr.threshold, q[i] <= 0.01);
        }
    }
    let ct = r_bh.combined_table().unwrap();
    assert!(ct.q_value.is_some());
    // With N = 10000, m = 300, alpha = 0.01: k_min = ceil(300 / (10001 * 0.01)) = 3 -> MC resolution warning
    assert!(
        r_bh.warnings
            .iter()
            .any(|w| w.contains("BH:") && w.contains("at least 3")),
        "{:?}",
        r_bh.warnings
    );

    // ReferenceR with BH: allowed with an extension notice in notices
    let r_ref = treewas(
        s,
        p,
        t,
        &TreeWasOptions {
            mode: Mode::ReferenceR,
            seed: Some(1),
            p_value_correct: Correction::By,
            tests: vec![Test::Terminal],
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        r_ref
            .notices
            .iter()
            .any(|n| n.contains("treewas-rs extension")),
        "{:?}",
        r_ref.notices
    );
    assert!(r_ref.tests[0].q_vals.is_some());
}

#[test]
fn poly_threshold_validation_notice_and_low_maf_warning() {
    use treewas::simulate::SimOptions;
    let (s, p, t) = load("small_binary");
    // invalid values rejected early
    for bad in [-0.01, 0.5, 0.8, f64::NAN, f64::INFINITY] {
        let o = TreeWasOptions {
            sim: SimOptions {
                poly_threshold: bad,
                ..Default::default()
            },
            ..Default::default()
        };
        assert!(treewas(s.clone(), p.clone(), t.clone(), &o).is_err());
    }
    // high poly_threshold on small_binary (30 tips): 30 * 0.25 = 7.5 -> warns about real loci with MAC < 8
    let hi = TreeWasOptions {
        seed: Some(1),
        tests: vec![Test::Terminal],
        n_snps_sim: Some(100),
        sim: SimOptions {
            poly_threshold: 0.25,
            ..Default::default()
        },
        ..Default::default()
    };
    let r_hi = treewas(s.clone(), p.clone(), t.clone(), &hi).unwrap();
    assert!(
        r_hi.warnings
            .iter()
            .any(|w| w.contains("minor-allele count") && w.contains("--poly-threshold")),
        "expected low-MAF warning, got: {:?}",
        r_hi.warnings
    );
    // poly_threshold == 0.0: no low-MAF warning and no R-mode notice in Native mode
    let zero = TreeWasOptions {
        seed: Some(1),
        tests: vec![Test::Terminal],
        n_snps_sim: Some(100),
        sim: SimOptions {
            poly_threshold: 0.0,
            ..Default::default()
        },
        ..Default::default()
    };
    let r_zero = treewas(s.clone(), p.clone(), t.clone(), &zero).unwrap();
    assert!(
        !r_zero
            .warnings
            .iter()
            .any(|w| w.contains("minor-allele count")),
        "unexpected low-MAF warning: {:?}",
        r_zero.warnings
    );
    assert!(r_zero.notices.is_empty(), "{:?}", r_zero.notices);
    // non-default poly_threshold in ReferenceR mode emits a deviation notice
    let r_mode = TreeWasOptions {
        mode: Mode::ReferenceR,
        seed: Some(1),
        tests: vec![Test::Terminal],
        n_snps_sim: Some(100),
        sim: SimOptions {
            poly_threshold: 0.05,
            ..Default::default()
        },
        ..Default::default()
    };
    let r_ref = treewas(s, p, t, &r_mode).unwrap();
    assert!(
        r_ref
            .notices
            .iter()
            .any(|n| n.contains("poly_threshold") && n.contains("deviates from R")),
        "expected R deviation notice, got: {:?}",
        r_ref.notices
    );
}
