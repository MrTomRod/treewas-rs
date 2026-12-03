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
