//! The ambiguous-state rule of ACCTRAN reconstruction on the 4-tip tree
//! `((a,b),(c,d))` (R reproducer `scratch/ambig/probe.R`; documented in
//! `validation/patches/README.md`).  Root = node 4.

use treewas::asr::{Acctran, PolytomyMode, SnpLevels};
use treewas::data::NA;
use treewas::newick::parse;

fn root_value(tips: [u8; 4], fixed: bool, logical: bool) -> f64 {
    let tree = parse("((a:1,b:1):1,(c:1,d:1):1);").unwrap();
    // R derives the levels from the whole matrix: NA is a third state
    let levels = SnpLevels {
        has0: true,
        has1: true,
        has_na: true,
    };
    let k = Acctran::new(&tree, levels, PolytomyMode::Exact).unwrap();
    let k = if fixed {
        k.fixed_ambiguity(true)
    } else {
        k.logical_output(logical)
    };
    let mut ws = k.workspace();
    let mut out = vec![0.0; k.n_nodes()];
    k.reconstruct_column(&tips, &mut out, &mut ws);
    // observed tips are returned unchanged
    for (i, &t) in tips.iter().enumerate() {
        if t == NA {
            assert!(out[i].is_nan());
        } else {
            assert_eq!(out[i], t as f64);
        }
    }
    out[4]
}

#[test]
fn upstream_rule_is_asymmetric_and_type_dependent() {
    // numeric input (real loci), R output of probe.R
    assert_eq!(root_value([0, 0, 1, 1], false, false), 0.5);
    assert_eq!(root_value([1, 1, NA, NA], false, false), 0.5);
    assert_eq!(root_value([0, 0, NA, NA], false, false), 0.0);
    assert!((root_value([0, 1, NA, NA], false, false) - 1.0 / 3.0).abs() < 1e-15);
    // logical input (simulated loci): every fractional value becomes TRUE
    assert_eq!(root_value([0, 0, 1, 1], false, true), 1.0);
    assert_eq!(root_value([1, 1, NA, NA], false, true), 1.0);
    assert_eq!(root_value([0, 0, NA, NA], false, true), 0.0);
    assert_eq!(root_value([0, 1, NA, NA], false, true), 1.0);
}

#[test]
fn fixed_rule_is_symmetric_and_independent_of_storage_type() {
    // weight of state 1 among the non-missing states
    assert_eq!(root_value([0, 0, 1, 1], true, false), 0.5);
    assert_eq!(root_value([1, 1, NA, NA], true, false), 1.0);
    assert_eq!(root_value([0, 0, NA, NA], true, false), 0.0);
    assert_eq!(root_value([0, 1, NA, NA], true, false), 0.5);
    assert_eq!(root_value([0, 1, 1, 1], true, false), 1.0);
    // all missing -> NA
    assert!(root_value([NA, NA, NA, NA], true, false).is_nan());
}
