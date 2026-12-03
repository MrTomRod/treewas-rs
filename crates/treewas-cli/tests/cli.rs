//! End-to-end tests of the `treewas` binary.

use assert_cmd::Command;
use predicates::prelude::PredicateStrExt;
use serde_json::Value;
use std::path::{Path, PathBuf};

fn datasets() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation/datasets")
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../treewas/tests/fixtures/pipeline")
}

fn cmd(dataset: &str, out: &Path) -> Command {
    let d = datasets().join(dataset);
    let mut c = Command::cargo_bin("treewas").unwrap();
    c.arg("run")
        .arg("--snps")
        .arg(d.join("snps.tsv"))
        .arg("--phen")
        .arg(d.join("phen.tsv"))
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--out")
        .arg(out)
        .args(["--seed", "1", "-q"]);
    c
}

fn json(p: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

#[test]
fn small_binary_matches_r_fixture() {
    let tmp = tempfile::tempdir().unwrap();
    let out = tmp.path().join("res/");
    cmd("small_binary", &out).assert().success();
    for f in [
        "loci.tsv",
        "significant.tsv",
        "summary.json",
        "tree.nwk",
        "phen_rec.tsv",
    ] {
        assert!(out.join(f).exists(), "{f} missing");
    }
    let s = json(&out.join("summary.json"));
    let want = json(&fixtures().join("small_binary/sig.json"));
    for t in ["terminal", "simultaneous", "subsequent"] {
        let got = s["tests"][t]["threshold"].as_f64().unwrap();
        let w = want[t]["sig_thresh"].as_f64().unwrap();
        assert!((got - w).abs() <= 1e-12 * w.abs(), "{t}: {got} vs {w}");
        assert_eq!(
            s["tests"][t]["n_significant"].as_u64().unwrap(),
            want[t]["n_sig"].as_u64().unwrap()
        );
    }
    let combined: Vec<&str> = s["combined_significant_loci"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let want_c: Vec<&str> = want["treeWAS.combined"]["combined"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert_eq!(combined, want_c);
    // significant table: header + one row per combined locus, G1P1 columns
    let sig = std::fs::read_to_string(out.join("significant.tsv")).unwrap();
    let mut lines = sig.lines();
    assert!(lines.next().unwrap().ends_with("G1P1\tG0P0\tG1P0\tG0P1"));
    assert_eq!(lines.count(), want_c.len());
    // per-locus table covers every locus
    let loci = std::fs::read_to_string(out.join("loci.tsv")).unwrap();
    assert_eq!(loci.lines().count(), 301);
    assert!(s["timings_seconds"]["total"].as_f64().unwrap() > 0.0);
}

#[test]
fn prefix_output_null_scores_and_options() {
    let tmp = tempfile::tempdir().unwrap();
    let prefix = tmp.path().join("run1");
    cmd("small_na", &prefix)
        .args([
            "--write-null",
            "--test",
            "terminal,subsequent",
            "--threads",
            "2",
        ])
        .args(["--p-value-correct", "none", "--snps-reconstruction", "ml"])
        .assert()
        .success();
    let null = std::fs::read_to_string(tmp.path().join("run1.null_scores.tsv")).unwrap();
    assert_eq!(null.lines().count(), 1 + 2950); // 295 loci after cleaning x 10
    assert!(
        null.lines()
            .next()
            .unwrap()
            .ends_with("terminal\tsubsequent")
    );
    let s = json(&tmp.path().join("run1.summary.json"));
    assert_eq!(s["data"]["n_loci"], 295);
    assert_eq!(
        s["data"]["removed_individuals"].as_array().unwrap().len(),
        2
    );
    assert!(!s["warnings"].as_array().unwrap().is_empty()); // missing phenotype
}

#[test]
fn categorical_strict_r_writes_pairwise_tables() {
    let tmp = tempfile::tempdir().unwrap();
    let out = tmp.path().join("cat/");
    cmd("categorical", &out)
        .args(["--phen-type", "categorical", "--strict-r"])
        .assert()
        .success();
    let n = std::fs::read_dir(&out)
        .unwrap()
        .filter(|e| {
            e.as_ref()
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with("pairwise.")
        })
        .count();
    assert_eq!(n, 6);
}

#[test]
fn mismatched_labels_fail_with_a_helpful_message() {
    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("small_binary");
    // phenotype of another dataset: ids do not match the tree
    let other = datasets().join("small_na/phen.tsv");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(d.join("snps.tsv"))
        .arg("--phen")
        .arg(other)
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--out")
        .arg(tmp.path().join("x/"))
        .arg("-q")
        .assert()
        .code(1)
        .stderr(predicates_contains("absent"));
}

#[test]
fn usage_errors_exit_with_code_2() {
    Command::cargo_bin("treewas")
        .unwrap()
        .args(["run", "--snps", "a"])
        .assert()
        .code(2);
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("--version")
        .assert()
        .success();
}

#[test]
fn missing_input_file_is_an_error() {
    let tmp = tempfile::tempdir().unwrap();
    Command::cargo_bin("treewas")
        .unwrap()
        .args([
            "run",
            "--snps",
            "/nonexistent/snps.tsv",
            "--phen",
            "p",
            "--tree",
            "t",
        ])
        .arg("--out")
        .arg(tmp.path())
        .arg("-q")
        .assert()
        .code(1)
        .stderr(predicates_contains("nonexistent"));
}

fn predicates_contains(s: &'static str) -> impl predicates::Predicate<[u8]> {
    predicates::str::contains(s).from_utf8()
}
