# <img src="docs/img/treewas-rs-animated.svg" alt="" width="40" height="40" align="top"> treewas-rs

A Rust implementation of **treeWAS**, the phylogenetic genome-wide association method for microbes of
Collins & Didelot (2018), with a command-line tool (`treewas`) and Python bindings. Given a genotype
matrix (TSV/CSV or Apache Parquet), a phenotype (binary, continuous, discrete or categorical) and a
user-supplied Newick tree, it runs parsimony or maximum-likelihood ancestral reconstruction, simulates
a null distribution on the tree, and reports terminal, simultaneous and subsequent scores, thresholds,
p-values (with Bonferroni, Benjamini–Hochberg `bh` or Benjamini–Yekutieli `by` correction) and
significant loci.

* **Documentation:** <https://mrtomrod.github.io/treewas-rs/> (inputs, outputs, options, modes,
  differences from R treeWAS, validation, benchmarks, and [version 1.0.0 / 2.0.0 plans](https://mrtomrod.github.io/treewas-rs/v1.0.0/)).
* **Status:** functionally complete and validated against the R package; version 1.0.0, not
  published to crates.io or PyPI.
* **How it was written:** the code, tests and documentation in this repository were written largely
  by an LLM (Claude) under human direction, using the R package as an oracle. Correctness rests on
  the comparisons documented under [Validation](https://mrtomrod.github.io/treewas-rs/validation/),
  not on line-by-line human review.
* **Licence:** GPL-3.0-or-later; see [`LICENSE`](LICENSE) and [`NOTICE`](NOTICE).

## Install

Requires Rust >= 1.88 (edition 2024). Clone with `--recurse-submodules --shallow-submodules` only
if you want to rebuild the R validation containers.

```sh
cargo build --release -p treewas-cli        # binary: target/release/treewas
cargo install --path crates/treewas-cli     # optional: installs `treewas` into ~/.cargo/bin
```

Apache Parquet input is enabled by default (`parquet` feature); pass `--no-default-features` for a
text-only build.

Python bindings (Python >= 3.10, numpy; pandas optional): `cd crates/treewas-py && uv sync && uv run maturin develop --release --uv`. See [Install](https://mrtomrod.github.io/treewas-rs/install/).

## Quick start

```sh
target/release/treewas run \
    --snps  validation/datasets/small_binary/snps.tsv \
    --phen  validation/datasets/small_binary/phen.tsv \
    --tree  validation/datasets/small_binary/tree.nwk \
    --out   results/ --seed 1
```

See [Quick start](https://mrtomrod.github.io/treewas-rs/quickstart/), [Inputs](https://mrtomrod.github.io/treewas-rs/usage/inputs/),
[Output files](https://mrtomrod.github.io/treewas-rs/usage/outputs/) and [Options](https://mrtomrod.github.io/treewas-rs/usage/options/)
(or `treewas run --help`).

Python: `res = treewas.treewas(snps, phen, "tree.nwk", seed=1)` — see [Python](https://mrtomrod.github.io/treewas-rs/usage/python/)
and [`crates/treewas-py/README.md`](crates/treewas-py/README.md). Rust library: `crates/treewas`
([Rust library](https://mrtomrod.github.io/treewas-rs/usage/rust/)).

## Attribution and citation

**treewas-rs is a derivative work: a port to Rust of the R package treeWAS.** The method and
original implementation are by **Caitlin Collins** and **Xavier Didelot**
([Collins & Didelot 2018](https://doi.org/10.1371/journal.pcbi.1005958);
<https://github.com/caitiecollins/treeWAS>, Copyright (C) 2017 Caitlin Collins; GPL). Algorithms
were also ported from phangorn, ape, phytools and R itself; see
[Citing & attribution](https://mrtomrod.github.io/treewas-rs/project/citing/) and [`NOTICE`](NOTICE)
for the full list.

If you use this software, please cite Collins & Didelot (2018):

```bibtex
@article{collins_phylogenetic_2018,
  title   = {A phylogenetic method to perform genome-wide association studies in microbes that accounts for population structure and recombination},
  author  = {Collins, Caitlin and Didelot, Xavier},
  journal = {PLOS Computational Biology},
  volume  = {14},
  number  = {2},
  pages   = {e1005958},
  year    = {2018},
  month   = feb,
  issn    = {1553-7358},
  doi     = {10.1371/journal.pcbi.1005958},
}
```

**This project is not affiliated with, sponsored by, or endorsed by the authors of treeWAS.** It
comes with no warranty (see the GNU General Public License, sections 15 and 16, in
[`LICENSE`](LICENSE)); differences from upstream R are documented under
[Differences from R treeWAS](https://mrtomrod.github.io/treewas-rs/differences/).

## Licence

GNU General Public License, version 3 or (at your option) any later version (`GPL-3.0-or-later`).
See [`LICENSE`](LICENSE), [`NOTICE`](NOTICE) and [License](https://mrtomrod.github.io/treewas-rs/project/license/).
