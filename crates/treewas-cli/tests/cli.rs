//! End-to-end tests of the `treewas` binary.

use assert_cmd::Command;
use predicates::prelude::PredicateStrExt;
use serde_json::Value;
use std::path::{Path, PathBuf};

fn datasets() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation/datasets")
}

/// A fixture file of reference R (falling back to upstream's where identical).
fn fixture(rel: &str) -> PathBuf {
    let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../treewas/tests/fixtures");
    let r = base.join("pipeline_reference").join(rel);
    if r.exists() {
        r
    } else {
        base.join("pipeline").join(rel)
    }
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
    cmd("small_binary", &out)
        .args(["--mode", "reference-r"])
        .assert()
        .success();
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
    let want = json(&fixture("small_binary/sig.json"));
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
    assert_eq!(s["settings"]["seed"], 1);
    assert_eq!(s["settings"]["mode"], "ReferenceR");
    assert!(
        s.get("timings_seconds").is_none(),
        "timings are not part of summary.json"
    );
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
        .args(["--phen-type", "categorical", "--mode", "reference-r"])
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

#[test]
fn native_is_the_default_and_independent_of_threads() {
    let tmp = tempfile::tempdir().unwrap();
    let a = tmp.path().join("a/");
    let b = tmp.path().join("b/");
    cmd("small_binary", &a)
        .args(["--threads", "1", "--write-null"])
        .assert()
        .success();
    cmd("small_binary", &b)
        .args(["--threads", "7", "--write-null"])
        .assert()
        .success();
    for f in [
        "loci.tsv",
        "significant.tsv",
        "null_scores.tsv",
        "phen_rec.tsv",
        "tree.nwk",
    ] {
        assert_eq!(
            std::fs::read(a.join(f)).unwrap(),
            std::fs::read(b.join(f)).unwrap(),
            "{f} differs between thread counts"
        );
    }
    let s = json(&a.join("summary.json"));
    assert_eq!(s["settings"]["mode"], "Native");
}

#[test]
fn seed_is_reported_when_not_given() {
    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("small_binary");
    let run = |out: &Path, seed: Option<u64>| {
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
            .arg("-q")
            .arg("--write-null");
        if let Some(s) = seed {
            c.args(["--seed", &s.to_string()]);
        }
        c.assert().success();
    };
    let a = tmp.path().join("a/");
    run(&a, None);
    let seed = json(&a.join("summary.json"))["settings"]["seed"]
        .as_u64()
        .unwrap();
    assert!(
        !json(&a.join("summary.json"))["settings"]["seed_given"]
            .as_bool()
            .unwrap()
    );
    let b = tmp.path().join("b/");
    run(&b, Some(seed));
    assert_eq!(
        std::fs::read(a.join("null_scores.tsv")).unwrap(),
        std::fs::read(b.join("null_scores.tsv")).unwrap()
    );
}

#[test]
fn categorical_with_only_the_terminal_test_still_writes_everything() {
    // used to fail at the pairwise step after all computations (R fails as well)
    let tmp = tempfile::tempdir().unwrap();
    let out = tmp.path().join("cat/");
    cmd("categorical", &out)
        .args(["--phen-type", "categorical", "--test", "terminal"])
        .assert()
        .success();
    assert!(out.join("summary.json").exists());
    let s = json(&out.join("summary.json"));
    assert!(s["pairwise"].is_array() || s["pairwise"].is_null());
}

#[test]
fn pairwise_file_names_are_sanitised_and_pairs_keep_r_order() {
    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("categorical");
    // labels with path separators
    let phen = std::fs::read_to_string(d.join("phen.tsv"))
        .unwrap()
        .replace("alpha", "a/../b")
        .replace("beta", "be ta");
    let phen_path = tmp.path().join("phen.tsv");
    std::fs::write(&phen_path, phen).unwrap();
    let out = tmp.path().join("o/");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(d.join("snps.tsv"))
        .arg("--phen")
        .arg(&phen_path)
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--out")
        .arg(&out)
        .args([
            "--seed",
            "1",
            "-q",
            "--phen-type",
            "categorical",
            "--mode",
            "reference-r",
        ])
        .assert()
        .success();
    let s = json(&out.join("summary.json"));
    let pairs = s["pairwise"].as_array().expect("pairwise array");
    assert_eq!(pairs.len(), 6);
    let idx: Vec<u64> = pairs.iter().map(|p| p["index"].as_u64().unwrap()).collect();
    assert_eq!(idx, vec![1, 2, 3, 4, 5, 6]);
    for p in pairs {
        let f = p["file"].as_str().unwrap();
        assert!(!f.contains('/'), "{f}");
        assert!(out.join(f).exists(), "{f}");
    }
    assert!(
        pairs
            .iter()
            .any(|p| p["name"].as_str().unwrap().contains("a/../b"))
    );
}

#[test]
fn huge_simulation_sizes_are_clean_errors() {
    let tmp = tempfile::tempdir().unwrap();
    cmd("small_binary", &tmp.path().join("x/"))
        .args(["--n-snps-sim", "1000000000000"])
        .assert()
        .code(1)
        .stderr(predicates_contains("error"));
    let f = tmp.path().join("ns.txt");
    std::fs::write(&f, "1e9\n").unwrap();
    cmd("small_binary", &tmp.path().join("y/"))
        .arg("--n-subs-poisson")
        .arg("1e9")
        .assert()
        .code(1)
        .stderr(predicates_contains("error"));
}

#[test]
fn tree_with_bom_and_crlf_is_read_and_multiple_trees_warn() {
    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("small_binary");
    let nwk = std::fs::read_to_string(d.join("tree.nwk")).unwrap();
    let t = tmp.path().join("tree.nwk");
    std::fs::write(&t, format!("\u{feff}{}\r\n{}\r\n", nwk.trim(), nwk.trim())).unwrap();
    let out = tmp.path().join("o/");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(d.join("snps.tsv"))
        .arg("--phen")
        .arg(d.join("phen.tsv"))
        .arg("--tree")
        .arg(&t)
        .arg("--out")
        .arg(&out)
        .args(["--seed", "1"])
        .assert()
        .success()
        .stderr(predicates_contains("more than one tree"));
}

#[test]
fn single_number_n_subs_is_a_one_class_distribution() {
    let tmp = tempfile::tempdir().unwrap();
    let f = tmp.path().join("ns.txt");
    std::fs::write(&f, "3\n").unwrap();
    let out = tmp.path().join("o/");
    cmd("small_binary", &out)
        .arg("--n-subs")
        .arg(&f)
        .assert()
        .success();
    let s = json(&out.join("summary.json"));
    assert_eq!(s["data"]["n_subs"]["counts"], serde_json::json!([3]));
}

#[test]
fn bh_and_by_cli_outputs_and_warnings() {
    let tmp = tempfile::tempdir().unwrap();

    // 1) BH on small_binary with n_snps_sim = 10000: recovers the 5 planted loci at q <= 0.01
    let out_bh = tmp.path().join("bh/");
    cmd("small_binary", &out_bh)
        .args(["--p-value-correct", "bh", "--n-snps-sim", "10000"])
        .assert()
        .success();
    let s = json(&out_bh.join("summary.json"));
    assert_eq!(s["settings"]["p_value_correct"], "bh");
    let combined: Vec<&str> = s["combined_significant_loci"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert_eq!(combined, vec!["L0034", "L0113", "L0144", "L0184", "L0250"]);
    // loci.tsv has <test>.q_value columns and <test>.significant matches q <= 0.01
    let loci = std::fs::read_to_string(out_bh.join("loci.tsv")).unwrap();
    let mut lines = loci.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert!(header.contains(&"terminal.q_value"), "{header:?}");
    assert!(header.contains(&"simultaneous.q_value"), "{header:?}");
    assert!(header.contains(&"subsequent.q_value"), "{header:?}");
    let q_idx = header
        .iter()
        .position(|&c| c == "terminal.q_value")
        .unwrap();
    let sig_idx = header
        .iter()
        .position(|&c| c == "terminal.significant")
        .unwrap();
    let mut n_sig = 0usize;
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        let q: f64 = cols[q_idx].parse().unwrap();
        let sig: u8 = cols[sig_idx].parse().unwrap();
        assert_eq!(sig == 1, q <= 0.01);
        if sig == 1 {
            n_sig += 1;
        }
    }
    assert_eq!(n_sig, 5);
    // significant.tsv has q.value.<test> columns
    let sig_tsv = std::fs::read_to_string(out_bh.join("significant.tsv")).unwrap();
    let sig_head: Vec<&str> = sig_tsv.lines().next().unwrap().split('\t').collect();
    assert!(sig_head.contains(&"q.value.terminal"), "{sig_head:?}");
    assert!(sig_head.contains(&"q.value.simultaneous"), "{sig_head:?}");
    assert!(sig_head.contains(&"q.value.subsequent"), "{sig_head:?}");
    assert_eq!(sig_tsv.lines().count(), 1 + 5);

    // 2) BH on small_binary with default n_snps_sim (3000): floor requires >= 10 hits at q <= 0.01,
    //    so 0 loci rejected, finite threshold in summary.json, and MC resolution warning present.
    let out_bh_def = tmp.path().join("bh_default/");
    cmd("small_binary", &out_bh_def)
        .args(["--p-value-correct", "bh"])
        .assert()
        .success();
    let s_def = json(&out_bh_def.join("summary.json"));
    assert_eq!(s_def["tests"]["terminal"]["n_significant"], 0);
    assert!(s_def["tests"]["terminal"]["threshold"].is_number());
    let warns: Vec<&str> = s_def["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert!(
        warns
            .iter()
            .any(|w| w.contains("BH:") && w.contains("at least 10") && w.contains("--n-snps-sim")),
        "{warns:?}"
    );

    // 3) BY in reference-r mode: succeeds and records extension notice
    let out_by_r = tmp.path().join("by_r/");
    cmd("small_binary", &out_by_r)
        .args([
            "--mode",
            "reference-r",
            "--p-value-correct",
            "by",
            "--test",
            "terminal",
        ])
        .assert()
        .success();
    let s_by = json(&out_by_r.join("summary.json"));
    assert_eq!(s_by["settings"]["p_value_correct"], "by");
    assert!(
        s_by["notices"]
            .as_array()
            .unwrap()
            .iter()
            .any(|n| n.as_str().unwrap().contains("treewas-rs extension")),
        "{:?}",
        s_by["notices"]
    );
}

#[test]
fn poly_threshold_cli_option_summary_validation_and_warning() {
    let tmp = tempfile::tempdir().unwrap();
    // default recorded in summary.json
    let out_def = tmp.path().join("def/");
    cmd("small_binary", &out_def)
        .args(["--test", "terminal", "--n-snps-sim", "100"])
        .assert()
        .success();
    let s_def = json(&out_def.join("summary.json"));
    assert_eq!(s_def["settings"]["poly_threshold"], 0.01);

    // custom value 0.25 triggers low-MAF warning on small_binary (30 tips)
    let out_hi = tmp.path().join("hi/");
    cmd("small_binary", &out_hi)
        .args([
            "--test",
            "terminal",
            "--n-snps-sim",
            "100",
            "--poly-threshold",
            "0.25",
        ])
        .assert()
        .success()
        .stderr(predicates_contains("--poly-threshold"));
    let s_hi = json(&out_hi.join("summary.json"));
    assert_eq!(s_hi["settings"]["poly_threshold"], 0.25);
    assert!(
        s_hi["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .any(|w| w.as_str().unwrap().contains("minor-allele count"))
    );

    // 0 is accepted (polymorphic loci with >= 1 copy of each allele)
    let out_zero = tmp.path().join("zero/");
    cmd("small_binary", &out_zero)
        .args([
            "--test",
            "terminal",
            "--n-snps-sim",
            "100",
            "--poly-threshold",
            "0",
        ])
        .assert()
        .success();
    let s_zero = json(&out_zero.join("summary.json"));
    assert_eq!(s_zero["settings"]["poly_threshold"], 0.0);

    // out-of-range values fail cleanly
    for bad in ["-0.1", "0.5", "0.9", "NaN"] {
        cmd("small_binary", &tmp.path().join("bad/"))
            .arg(format!("--poly-threshold={bad}"))
            .assert()
            .code(1)
            .stderr(predicates_contains("poly-threshold"));
    }
}

#[cfg(feature = "parquet")]
#[test]
fn parquet_inputs_match_tsv_run_identically() {
    use arrow_array::{ArrayRef, Float64Array, RecordBatch, StringArray, UInt8Array};
    use arrow_schema::{DataType, Field, Schema};
    use parquet::arrow::ArrowWriter;
    use std::sync::Arc;
    use treewas::io::{PhenotypeReadOptions, SnpReadOptions, read_phenotype, read_snp_matrix};

    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("small_binary");
    let snps = read_snp_matrix(d.join("snps.tsv"), &SnpReadOptions::default()).unwrap();
    let phen = read_phenotype(d.join("phen.tsv"), &PhenotypeReadOptions::default()).unwrap();

    // Write wide SNPs parquet
    let wide_path = tmp.path().join("snps_wide.parquet");
    {
        let mut fields = vec![Field::new("id", DataType::Utf8, false)];
        let mut cols: Vec<ArrayRef> = vec![Arc::new(StringArray::from(snps.row_names().to_vec()))];
        for (j, name) in snps.col_names().iter().enumerate() {
            fields.push(Field::new(name, DataType::UInt8, false));
            cols.push(Arc::new(UInt8Array::from(snps.col(j).to_vec())));
        }
        let batch = RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).unwrap();
        let mut w = ArrowWriter::try_new(
            std::fs::File::create(&wide_path).unwrap(),
            batch.schema(),
            None,
        )
        .unwrap();
        w.write(&batch).unwrap();
        w.close().unwrap();
    }

    // Write transposed SNPs parquet
    let tr_path = tmp.path().join("snps_tr.pq");
    {
        let mut fields = vec![Field::new("locus", DataType::Utf8, false)];
        let mut cols: Vec<ArrayRef> = vec![Arc::new(StringArray::from(snps.col_names().to_vec()))];
        for (i, name) in snps.row_names().iter().enumerate() {
            fields.push(Field::new(name, DataType::UInt8, false));
            cols.push(Arc::new(UInt8Array::from(snps.row(i))));
        }
        let batch = RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).unwrap();
        let mut w = ArrowWriter::try_new(
            std::fs::File::create(&tr_path).unwrap(),
            batch.schema(),
            None,
        )
        .unwrap();
        w.write(&batch).unwrap();
        w.close().unwrap();
    }

    // Write phenotype parquet
    let phen_path = tmp.path().join("phen.parquet");
    {
        let schema = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("phen", DataType::Float64, true),
        ]));
        let vals: Vec<Option<f64>> = (0..phen.len()).map(|i| phen.value(i)).collect();
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(StringArray::from(phen.names().to_vec())) as ArrayRef,
                Arc::new(Float64Array::from(vals)),
            ],
        )
        .unwrap();
        let mut w = ArrowWriter::try_new(
            std::fs::File::create(&phen_path).unwrap(),
            batch.schema(),
            None,
        )
        .unwrap();
        w.write(&batch).unwrap();
        w.close().unwrap();
    }

    let out_tsv = tmp.path().join("tsv/");
    cmd("small_binary", &out_tsv).assert().success();

    let out_wide = tmp.path().join("wide/");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(&wide_path)
        .arg("--phen")
        .arg(&phen_path)
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--out")
        .arg(&out_wide)
        .args(["--seed", "1", "-q"])
        .assert()
        .success();

    let out_tr = tmp.path().join("tr/");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(&tr_path)
        .arg("--transpose")
        .arg("--phen")
        .arg(&phen_path)
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--out")
        .arg(&out_tr)
        .args(["--seed", "1", "-q"])
        .assert()
        .success();

    for f in ["loci.tsv", "significant.tsv", "phen_rec.tsv", "tree.nwk"] {
        let want = std::fs::read(out_tsv.join(f)).unwrap();
        assert_eq!(
            std::fs::read(out_wide.join(f)).unwrap(),
            want,
            "wide parquet {f} differs from TSV"
        );
        assert_eq!(
            std::fs::read(out_tr.join(f)).unwrap(),
            want,
            "transposed parquet {f} differs from TSV"
        );
    }
}

/// Finding 2: `loci.tsv` must agree with `summary.json` / `significant.tsv`
/// at native tie boundaries (score within 1e-10 relative of the threshold).
#[test]
fn loci_significant_column_follows_the_significant_set_at_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    std::fs::write(
        d.join("tree.nwk"),
        "(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);\n",
    )
    .unwrap();
    std::fs::write(
        d.join("phen.tsv"),
        "id\tphen\na\t1\nb\t1\nc\t1\nd\t0.5\ne\t0.50000000004\nf\t0\ng\t0\nh\t0\n",
    )
    .unwrap();
    std::fs::write(
        d.join("snps.tsv"),
        "id\tL1\tL2\na\t1\t0\nb\t1\t1\nc\t1\t0\nd\t0\t1\ne\t1\t0\nf\t0\t1\ng\t0\t0\nh\t0\t1\n",
    )
    .unwrap();
    std::fs::write(d.join("ns.txt"), "1\n").unwrap();
    let out = d.join("o/");
    Command::cargo_bin("treewas")
        .unwrap()
        .arg("run")
        .arg("--snps")
        .arg(d.join("snps.tsv"))
        .arg("--phen")
        .arg(d.join("phen.tsv"))
        .arg("--tree")
        .arg(d.join("tree.nwk"))
        .arg("--n-subs")
        .arg(d.join("ns.txt"))
        .args([
            "--n-snps-sim",
            "200",
            "--p-value",
            "0.01",
            "--seed",
            "1",
            "-q",
        ])
        .arg("--out")
        .arg(&out)
        .assert()
        .success();
    let s = json(&out.join("summary.json"));
    let loci = std::fs::read_to_string(out.join("loci.tsv")).unwrap();
    let mut lines = loci.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    for t in ["terminal", "simultaneous", "subsequent"] {
        let col = head
            .iter()
            .position(|h| *h == format!("{t}.significant"))
            .unwrap();
        let mut from_loci: Vec<String> = rows
            .iter()
            .filter(|r| r[col] == "1")
            .map(|r| r[0].to_string())
            .collect();
        let mut from_summary: Vec<String> = s["tests"][t]["significant_loci"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_str().unwrap().to_string())
            .collect();
        from_loci.sort();
        from_summary.sort();
        assert_eq!(from_loci, from_summary, "{t}");
    }
}

/// Finding 3: in a numeric phenotype `1` and `1.0` (and `0` / `-0`) are the
/// same level, as in R.
#[test]
fn numeric_spellings_are_one_categorical_level() {
    let tmp = tempfile::tempdir().unwrap();
    let d = datasets().join("categorical");
    // numeric labels for the levels of the `categorical` dataset
    let labels = [
        ("alpha", "1"),
        ("beta", "2"),
        ("gamma", "3"),
        ("delta", "4"),
    ];
    let mut phen = std::fs::read_to_string(d.join("phen.tsv")).unwrap();
    for (from, to) in labels {
        phen = phen.replace(from, to);
    }
    let canonical = tmp.path().join("phen0.tsv");
    std::fs::write(&canonical, &phen).unwrap();
    let respelled: String = phen
        .lines()
        .enumerate()
        .map(|(i, l)| {
            let (id, v) = l.split_once('\t').unwrap();
            let v = match (i % 2, v) {
                (1, "2") => "2.0",
                (1, "3") => "3.00",
                (_, "1") => "1.0",
                (_, "4") => "4e0",
                (_, v) => v,
            };
            format!("{id}\t{v}\n")
        })
        .collect();
    let phen_path = tmp.path().join("phen.tsv");
    std::fs::write(&phen_path, respelled).unwrap();
    let run = |phen: &Path, out: &Path| {
        Command::cargo_bin("treewas")
            .unwrap()
            .arg("run")
            .arg("--snps")
            .arg(d.join("snps.tsv"))
            .arg("--phen")
            .arg(phen)
            .arg("--tree")
            .arg(d.join("tree.nwk"))
            .arg("--out")
            .arg(out)
            .args(["--seed", "1", "-q", "--phen-type", "categorical"])
            .assert()
            .success();
    };
    let (a, b) = (tmp.path().join("a/"), tmp.path().join("b/"));
    run(&canonical, &a);
    run(&phen_path, &b);
    let (sa, sb) = (json(&a.join("summary.json")), json(&b.join("summary.json")));
    assert_eq!(sa["pairwise"], sb["pairwise"]);
    assert_eq!(sa["pairwise"].as_array().unwrap().len(), 6);
    for f in ["significant.tsv", "loci.tsv"] {
        assert_eq!(
            std::fs::read_to_string(a.join(f)).unwrap(),
            std::fs::read_to_string(b.join(f)).unwrap(),
            "{f}"
        );
    }
}

/// Finding 5: `tree.nwk` ends with a single `;`.
#[test]
fn tree_nwk_has_a_single_semicolon() {
    let tmp = tempfile::tempdir().unwrap();
    let out = tmp.path().join("o/");
    cmd("small_binary", &out).assert().success();
    let t = std::fs::read_to_string(out.join("tree.nwk")).unwrap();
    assert!(t.trim_end().ends_with(';') && !t.contains(";;"), "{t}");
}

/// Finding 9: `--threads 0` is a usage error (it used to mean "all cores"
/// while `summary.json` said 0).
#[test]
fn zero_threads_is_a_usage_error() {
    let tmp = tempfile::tempdir().unwrap();
    cmd("small_binary", &tmp.path().join("o/"))
        .args(["--threads", "0"])
        .assert()
        .code(2);
    let out = tmp.path().join("p/");
    cmd("small_binary", &out)
        .args(["--threads", "2"])
        .assert()
        .success();
    assert_eq!(json(&out.join("summary.json"))["settings"]["threads"], 2);
}
