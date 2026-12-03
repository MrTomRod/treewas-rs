//! Regression tests for the 1.1.1 bugfix release (see docs/v1.0.0.md).

use treewas::asr::{TieBreak, ml_snps};
use treewas::data::SnpMatrix;
use treewas::newick;

fn balanced_newick(ids: &[String]) -> String {
    if ids.len() == 1 {
        return format!("{}:0.2", ids[0]);
    }
    let m = ids.len() / 2;
    format!(
        "({},{}):0.2",
        balanced_newick(&ids[..m]),
        balanced_newick(&ids[m..])
    )
}

/// Finding 1: discrete ML reconstruction underflowed to NaN on large trees.
#[test]
fn ml_does_not_underflow_on_large_trees() {
    let n = 2048usize;
    let ids: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
    let text = format!(
        "({},{});",
        balanced_newick(&ids[..n / 2]),
        balanced_newick(&ids[n / 2..])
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
    for col in 0..2 {
        let nan = (n..nn).filter(|&i| rec.data[col * nn + i].is_nan()).count();
        assert_eq!(nan, 0, "column {col}: {nan} NaN internal nodes");
    }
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
