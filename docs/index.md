# <img src="img/treewas-rs-animated.svg" alt="" width="40" height="40" align="top"> treewas-rs

A Rust implementation of **treeWAS**, the phylogenetic genome-wide association method for microbes
of Collins & Didelot (2018), with a command-line tool (`treewas`) and Python bindings.

treeWAS tests every locus for association with a phenotype while accounting for the population
structure given by a phylogeny. It computes three association scores from ancestral state
reconstructions on the tree and compares them with a null distribution obtained by simulating loci
on the same tree. This repository reimplements the computation of the R package for a user-supplied
tree: genotype matrix, phenotype and Newick tree in, scores, thresholds, p-values and significant
loci out. Parsimony and maximum-likelihood reconstruction, binary, continuous, discrete and
categorical phenotypes, and all three tests are supported. Tree building, plots and the simulation
of associated data are not (see [Not ported](differences.md#not-ported)).

- **Status:** functionally complete and validated against the R package (see
  [Validation](validation.md)); version 1.1.1, not published to crates.io or PyPI.
- **How it was written:** the code, tests and documentation in this repository were written largely
  by an LLM (Claude) under human direction, using the R package as an oracle. Correctness rests on
  the comparisons described under [Validation](validation.md), not on line-by-line human review.
- **Licence:** GPL-3.0-or-later; see [License](project/license.md),
  [`LICENSE`](https://github.com/MrTomRod/treewas-rs/blob/master/LICENSE) and
  [`NOTICE`](https://github.com/MrTomRod/treewas-rs/blob/master/NOTICE).

!!! note "Affiliation and warranty"
    **treewas-rs is a derivative work (a port to Rust of the R package treeWAS), and is not
    affiliated with, sponsored by, or endorsed by the authors of treeWAS.** It comes with no
    warranty (see the GNU General Public License, sections 15 and 16, in
    [`LICENSE`](https://github.com/MrTomRod/treewas-rs/blob/master/LICENSE)). Differences from the
    original R package are documented under [Differences from R treeWAS](differences.md).

## Upstream documentation

The method itself, data preparation and interpretation of treeWAS results are documented in the
upstream R package:

- [treeWAS Wiki](https://github.com/caitiecollins/treeWAS/wiki) (how treeWAS works, data cleaning,
  function arguments, interpreting output)
- [treeWAS Vignette](https://github.com/caitiecollins/treeWAS/blob/master/vignettes/treeWAS_vignette.Rmd)
- Collins C, Didelot X (2018). *PLOS Computational Biology* 14(2): e1005958.
  [doi:10.1371/journal.pcbi.1005958](https://doi.org/10.1371/journal.pcbi.1005958)

The upstream wiki describes the unpatched R package; where it differs from this port's behaviour,
[Differences from R treeWAS](differences.md) takes precedence.

## Where to go next

- [Install](install.md) the CLI, Python bindings or Rust crate from source.
- [Quick start](quickstart.md) with the bundled small dataset.
- [Method](method.md) for a brief overview and links to the upstream explanation.
- [Inputs](usage/inputs.md), [Output files](usage/outputs.md), [Options](usage/options.md),
  [Python](usage/python.md) and [Rust library](usage/rust.md).
- [Modes](modes.md), [Differences from R treeWAS](differences.md), [Validation](validation.md) and
  [Performance](performance.md).
- [Versions & roadmap](v1.0.0.md) for 1.x release notes (latest: 1.1.1) and what is planned for 2.0.0.
- [Citing & attribution](project/citing.md) for citation details and upstream credits.
