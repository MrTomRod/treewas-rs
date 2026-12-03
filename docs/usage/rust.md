# Rust library

The core library crate lives in
[`crates/treewas/`](https://github.com/MrTomRod/treewas-rs/tree/master/crates/treewas) (not
published to crates.io; depend on it by path or git URL). Generate and browse the complete rustdoc
API locally with:

```sh
cargo doc --workspace --no-deps --open
```

## Reading from files

The one-call entry point is `treewas::pipeline::treewas`, re-exported along with common types in
`treewas::prelude`. `read_snp_matrix` and `read_phenotype` accept both delimited text (optionally
`.gz`) and Apache Parquet files (when the default `parquet` feature is enabled):

```rust
use treewas::prelude::*;

fn main() -> treewas::Result<()> {
    let snps = read_snp_matrix("snps.tsv", &SnpReadOptions::default())?;
    let phen = read_phenotype("phen.tsv", &PhenotypeReadOptions::default())?;
    let tree = read_tree("tree.nwk")?;
    let opts = TreeWasOptions {
        seed: Some(1),
        mode: Mode::Native,
        ..Default::default()
    };
    let result = treewas(snps, phen, tree, &opts)?;
    println!("{} significant loci", result.combined.len());
    Ok(())
}
```

## In-memory inputs

Inputs can be constructed directly without files using `SnpMatrix::from_row_major` (genotypes `0`,
`1` or `treewas::data::NA`), `Phenotype::from_numeric` / `Phenotype::from_strings` and
`treewas::newick::parse`:

```rust
use treewas::data::{Phenotype, SnpMatrix};
use treewas::newick;
use treewas::pipeline::{treewas, Mode, TreeWasOptions};

fn main() -> treewas::Result<()> {
    let ids: Vec<String> = "abcdefgh".chars().map(|c| c.to_string()).collect();
    let tree = newick::parse("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);")?;

    // Individuals in rows, loci in columns (row-major), 0/1 genotypes
    let genotypes: [[u8; 3]; 8] = [
        [1, 0, 1], [1, 0, 0], [1, 1, 0], [1, 1, 1],
        [0, 0, 1], [0, 0, 0], [0, 1, 0], [0, 1, 1],
    ];
    let flat: Vec<u8> = genotypes.iter().flatten().copied().collect();
    let loci = vec!["L1".to_string(), "L2".to_string(), "L3".to_string()];

    let snps = SnpMatrix::from_row_major(ids.clone(), loci, &flat)?;
    let phen = Phenotype::from_numeric(ids, vec![1., 1., 1., 1., 0., 0., 0., 0.])?;

    let opts = TreeWasOptions {
        seed: Some(1),
        mode: Mode::Native,
        ..Default::default()
    };
    let result = treewas(snps, phen, tree, &opts)?;
    assert_eq!(result.tests.len(), 3); // terminal, simultaneous, subsequent
    assert_eq!(result.tests[0].corr_dat.len(), 3); // one terminal score per locus
    assert_eq!(result.n_snps_sim, 30); // 10 x the number of loci
    Ok(())
}
```

## Modules

| Module | Contents |
|---|---|
| `pipeline` | Top-level driver (`treewas`, `TreeWasOptions`, `TreeWasResult`, `Mode`) |
| `data`, `io` | `SnpMatrix`, `Phenotype`, file readers |
| `tree`, `newick` | `ape`-compatible phylogeny (`Tree`, reorder, `drop_tip`, midpoint rooting, Newick parser) |
| `asr` | Ancestral state reconstruction (Fitch counts, ACCTRAN, discrete ML, continuous `fastAnc`) |
| `simulate` | Null SNP simulation (R-compatible plan and native plan) |
| `scores` | Terminal, simultaneous and subsequent association scores |
| `significance` | Thresholds, p-values and result tables |
| `rng`, `rstats` | R-compatible Mersenne Twister / `sample()` and statistics helpers |
