# Citing & attribution

**treewas-rs is a derivative work: a port to Rust of the R package treeWAS.** The method and the
original implementation are by **Caitlin Collins** and **Xavier Didelot**:

- Collins C, Didelot X (2018). A phylogenetic method to perform genome-wide association studies in
  microbes that accounts for population structure and recombination. *PLOS Computational Biology*
  14(2): e1005958.
  [doi:10.1371/journal.pcbi.1005958](https://doi.org/10.1371/journal.pcbi.1005958)
- Original R package (Copyright (C) 2017 Caitlin Collins; GPL):
  <https://github.com/caitiecollins/treeWAS> (this repository is validated against commit
  `f44fe94`, vendored as the submodule `vendor/treeWAS`).
- Collins C (2019). *A phylogenetic method to perform genome-wide association studies in microbes.*
  PhD thesis, Imperial College London.
  [doi:10.25560/80091](https://doi.org/10.25560/80091)
  (<http://spiral.imperial.ac.uk/handle/10044/1/80091>).

## BibTeX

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

## Other upstream works

Algorithms were also ported from **phangorn** (Klaus Schliep et al.), **ape** (Emmanuel Paradis et
al.), **phytools** (Liam J. Revell) and from the sources of **R** itself (R Core Team): see
[`NOTICE`](https://github.com/MrTomRod/treewas-rs/blob/master/NOTICE) for authors and licences.
Their sources, at the exact versions the port was validated against, are vendored as pristine git
submodules in `vendor/` (see
[`validation/README.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/README.md)
for the pinned commits). Originals:

- [phangorn](https://github.com/KlausVigo/phangorn) (the submodule is the read-only CRAN mirror of
  release 2.12.1)
- [ape](https://github.com/emmanuelparadis/ape)
- [phytools](https://github.com/liamrevell/phytools)
- [R](https://www.r-project.org/) (git mirror of the sources:
  <https://github.com/wch/r-source>)

This project was inspired by an earlier Python implementation, **treeWASpy** by Fabian Gribi
(<https://github.com/fgribi/treeWASpy>); no code was taken from it.

## Patches and forks

Fixes to upstream behaviour are maintained as patches in
[`validation/patches/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/patches) and
are being offered upstream.

The fixes of
[`validation/patches/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/patches) are
also available as branches of the maintainer's forks, kept separate from the upstream sources
listed above:

- [treeWAS `reference-fixes`](https://github.com/MrTomRod/treeWAS/tree/reference-fixes) (11
  commits on upstream `f44fe94`)
- [phangorn `reference-fixes`](https://github.com/MrTomRod/phangorn/tree/reference-fixes) (4
  commits on upstream tag `v2.12.1`; the reference image applies only 0001 and 0003)

`validation/patches/` remains the canonical copy used to build the reference image.

## Affiliation and warranty

**This project is not affiliated with, sponsored by, or endorsed by the authors of treeWAS.** It
comes with no warranty (see the GNU General Public License, sections 15 and 16, in
[`LICENSE`](https://github.com/MrTomRod/treewas-rs/blob/master/LICENSE)); differences from the
original behaviour are documented under [Differences from R treeWAS](../differences.md).
