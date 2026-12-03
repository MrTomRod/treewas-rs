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
        assert!((0..3).any(|t| !tab.score[t][i].is_nan()));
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
fn strict_logical_input_coerces_real_loci_like_simulated_ones() {
    let (s, p, t) = load("small_na");
    let strict = TreeWasOptions {
        mode: Mode::UpstreamR,
        ..opts()
    };
    let a = treewas(s.clone(), p.clone(), t.clone(), &strict).unwrap();
    let o = TreeWasOptions {
        logical_input: true,
        ..strict.clone()
    };
    let b = treewas(s, p, t, &o).unwrap();
    // simulated scores are unchanged, terminal scores too; the real
    // reconstruction-based scores see 1 instead of the fractional states
    assert_eq!(a.tests[1].corr_sim, b.tests[1].corr_sim);
    assert_eq!(a.tests[0].corr_dat, b.tests[0].corr_dat);
    assert!(
        a.tests[1].corr_dat != b.tests[1].corr_dat || a.tests[2].corr_dat != b.tests[2].corr_dat
    );
}
