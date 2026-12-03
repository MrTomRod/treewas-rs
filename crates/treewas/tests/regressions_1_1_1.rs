//! Regression tests for the 1.1.1 bugfix release (see docs/v1.0.0.md).

use treewas::asr::{TieBreak, ml_snps};
use treewas::data::SnpMatrix;
use treewas::newick;

fn balanced_newick(ids: &[String], bl: &str) -> String {
    if ids.len() == 1 {
        return format!("{}:{bl}", ids[0]);
    }
    let m = ids.len() / 2;
    format!(
        "({},{}):{bl}",
        balanced_newick(&ids[..m], bl),
        balanced_newick(&ids[m..], bl)
    )
}

/// ML reconstruction of two pseudo-random columns on a balanced tree with
/// every branch of length `bl`; returns the number of NaN internal nodes.
fn ml_nan_count(n: usize, bl: &str) -> usize {
    let ids: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
    let text = format!(
        "({},{});",
        balanced_newick(&ids[..n / 2], bl),
        balanced_newick(&ids[n / 2..], bl)
    );
    let tree = newick::parse(&text).unwrap();
    // two columns of pseudo-random genotypes (xorshift, no extra deps)
    let mut x = 0x2545F4914F6CDD1Du64;
    let mut data = Vec::with_capacity(n * 2);
    for _ in 0..n * 2 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        data.push((x >> 32) as u8 & 1);
    }
    let m = SnpMatrix::new(ids, vec!["a".into(), "b".into()], data).unwrap();
    let rec = ml_snps(&m, &tree, TieBreak::First).unwrap();
    let nn = rec.n_nodes;
    (0..2)
        .map(|col| (n..nn).filter(|&i| rec.data[col * nn + i].is_nan()).count())
        .sum()
}

/// Finding 1: discrete ML reconstruction underflowed to NaN on large trees.
#[test]
fn ml_does_not_underflow_on_large_trees() {
    assert_eq!(ml_nan_count(2048, "0.2"), 0);
}

/// Tiny positive branch lengths (< 1e-31) need more than one 2^100 rescale
/// step per row.
#[test]
fn ml_does_not_underflow_on_tiny_branch_lengths() {
    assert_eq!(ml_nan_count(2048, "1e-60"), 0);
}

/// Finding 5: `to_newick` already ends with `;`.
#[test]
fn to_newick_has_single_semicolon() {
    let tree = newick::parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
    let s = newick::to_newick(&tree);
    assert!(s.ends_with(';') && !s.ends_with(";;"), "{s}");
}

/// Finding 3: numeric spellings of one number are one level.
#[test]
fn numeric_phenotype_spellings_are_canonical() {
    use treewas::data::Phenotype;
    let names: Vec<String> = (0..6).map(|i| format!("s{i}")).collect();
    let raw = ["1", "1.0", "1e0", "0", "-0", "0.50"]
        .iter()
        .map(|s| Some(s.to_string()))
        .collect();
    let p = Phenotype::from_strings(names.clone(), raw).unwrap();
    assert_eq!(p.levels(), vec!["0", "0.5", "1"]);
    for i in 0..3 {
        assert_eq!(p.raw(i), Some("1"));
    }
    assert_eq!(p.raw(4), Some("0"));
    // text phenotypes keep their spelling
    let raw = ["1", "1.0", "x", "x", "y", "y"]
        .iter()
        .map(|s| Some(s.to_string()))
        .collect();
    let p = Phenotype::from_strings(names.clone(), raw).unwrap();
    assert_eq!(p.raw(1), Some("1.0"));
    // -0.0 and 0.0 from numeric input are one level
    let p = Phenotype::from_numeric(names, vec![0.0, -0.0, 1.0, 1.0, 2.0, 2.0]).unwrap();
    assert_eq!(p.levels(), vec!["0", "1", "2"]);
    assert_eq!(p.raw(0), p.raw(1));
}

/// Finding 9: `threads = Some(0)` used to be silently "all cores".
#[test]
fn zero_threads_is_an_error() {
    use treewas::data::Phenotype;
    use treewas::pipeline::{TreeWasOptions, treewas as run};
    let tree = newick::parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
    let names: Vec<String> = "abcd".chars().map(String::from).collect();
    let snps = SnpMatrix::new(names.clone(), vec!["L".into()], vec![1, 1, 0, 0]).unwrap();
    let phen = Phenotype::from_numeric(names, vec![1., 1., 0., 0.]).unwrap();
    let o = TreeWasOptions {
        threads: Some(0),
        seed: Some(1),
        ..Default::default()
    };
    assert!(run(snps, phen, tree, &o).is_err());
}

/// Finding 11: a discrete phenotype with > 200 states and > 75 % unique
/// values makes R switch parsimony to ML, which supports at most 200 states.
/// Native mode keeps parsimony (with a notice); the R modes report a clear
/// error.
#[test]
fn many_state_phenotype_falls_back_to_parsimony_in_native_mode() {
    use treewas::data::Phenotype;
    use treewas::pipeline::{Mode, PhenType, TreeWasOptions, treewas as run};
    let n = 300usize;
    let ids: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
    let tree = newick::parse(&format!("{};", balanced_newick(&ids, "0.2"))).unwrap();
    let mut x = 88172645463325252u64;
    let mut data = Vec::new();
    for _ in 0..n * 20 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        data.push((x >> 40) as u8 & 1);
    }
    let cols: Vec<String> = (0..20).map(|j| format!("L{j}")).collect();
    let snps = SnpMatrix::new(ids.clone(), cols, data).unwrap();
    // 270 distinct values among 300 individuals (90 %)
    let vals: Vec<f64> = (0..n).map(|i| (i % 270) as f64).collect();
    let phen = Phenotype::from_numeric(ids, vals).unwrap();
    let o = TreeWasOptions {
        mode: Mode::Native,
        phen_type: Some(PhenType::Discrete),
        n_snps_sim: Some(100),
        seed: Some(1),
        ..Default::default()
    };
    let r = run(snps.clone(), phen.clone(), tree.clone(), &o).unwrap();
    assert!(
        r.notices.iter().any(|m| m.contains("200")),
        "{:?}",
        r.notices
    );
    // R modes: a clear error rather than a silent change
    let o = TreeWasOptions {
        mode: Mode::ReferenceR,
        ..o
    };
    let e = run(snps, phen, tree, &o).unwrap_err().to_string();
    assert!(e.contains("200") && e.contains("continuous"), "{e}");
}

/// Phenotype `1, 1.0, 2, 3, foo` is categorical (R keeps the column
/// character); dropping `foo` (all-NA genotypes) must not make it numeric
/// halfway, which used to produce duplicate levels in the pairwise tables.
#[test]
fn subsetting_does_not_change_phenotype_type() {
    use treewas::data::{NA, Phenotype};
    use treewas::pipeline::{Mode, PhenType, TreeWasOptions, treewas as run};
    let n = 80usize;
    let ids: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
    let tree = newick::parse(&format!("{};", balanced_newick(&ids, "0.2"))).unwrap();
    // one clade per phenotype level
    let spell = ["1", "1.0", "2", "3"];
    let raw: Vec<Option<String>> = (0..n)
        .map(|i| {
            Some(if i == n - 1 {
                "foo".to_string()
            } else {
                spell[i * 4 / n].to_string()
            })
        })
        .collect();
    let phen = Phenotype::from_strings(ids.clone(), raw).unwrap();
    let mut x = 88172645463325252u64;
    let mut data = Vec::new();
    for _ in 0..n * 10 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        data.push((x >> 40) as u8 & 1);
    }
    // loci 0..4 follow the clades (3 = signal in the first two clades)
    for j in 0..4 {
        for i in 0..n {
            data[j * n + i] = u8::from(i * 4 / n == j || (i * 4 / n + j) % 4 == 0);
        }
    }
    // the individual `foo` has no genotypes at all
    for j in 0..10 {
        data[j * n + n - 1] = NA;
    }
    let cols: Vec<String> = (0..10).map(|j| format!("L{j}")).collect();
    let snps = SnpMatrix::new(ids, cols, data).unwrap();
    let o = TreeWasOptions {
        mode: Mode::Native,
        phen_type: Some(PhenType::Categorical),
        n_snps_sim: Some(50),
        seed: Some(1),
        ..Default::default()
    };
    let r = run(snps, phen, tree, &o).unwrap();
    let pw = r
        .pairwise
        .expect("categorical phenotype has pairwise tests");
    // four levels (`1` and `1.0` are different strings), six distinct pairs
    assert_eq!(pw.pairs.len(), 6);
    let mut names: Vec<String> = pw.pairs.iter().map(|p| p.name.clone()).collect();
    names.sort();
    names.dedup();
    assert_eq!(names.len(), 6);
}
