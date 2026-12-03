# Validation against R

The Rust port is checked against golden fixtures produced by the original R code in containers (R is *not* needed on the
host).  Two R environments exist:

| image | contents | fixtures |
|---|---|---|
| `treewas-ref` (**upstream R**) | R 4.5.2, ape 5.8-1, phangorn 2.12.1, phytools 2.5-2, treeWAS 1.0 (commit f44fe94), unmodified | `crates/treewas/tests/fixtures/pipeline/` |
| `treewas-reference` (**reference R**) | the same with the patches of `validation/patches/{phangorn,treeWAS}` applied | `crates/treewas/tests/fixtures/pipeline_reference/` |

Rust modes: `Mode::UpstreamR` is validated against upstream R, `Mode::ReferenceR` against reference R, `Mode::Native` against
reference R statistically and through its downstream computations (see `FIXTURES.md`).

## Build the images

The build inputs are self-contained after cloning with submodules:

```sh
git clone --recurse-submodules <this repository>      # or, in an existing clone: git submodule update --init
```

The pinned sources (all upstream, pristine, see [`NOTICE`](../NOTICE) for the licences):

| submodule | repository | pinned | corresponds to |
|---|---|---|---|
| `vendor/treeWAS` | https://github.com/caitiecollins/treeWAS (authors) | `f44fe94e394d955e5b68c3e68b4a82c5b105f1c5` | treeWAS 1.0 head used for all fixtures; copied into the image by `Containerfile` |
| `vendor/phangorn` | https://github.com/cran/phangorn (read-only CRAN mirror; authors' repo: https://github.com/KlausVigo/phangorn) | `1deb35d9618688613e0947eff6521e3334005f7c` (tag `2.12.1`) | phangorn 2.12.1, **byte-identical** to the CRAN tarball; patched and installed by `Containerfile.reference` |
| `vendor/ape` | https://github.com/emmanuelparadis/ape (authors) | `247cc1fb533ce31a8dad11c5ed24d5df838bc407` ("update for v. 5.8-1") | ape 5.8-1: every source file (`R/`, `src/`, `man/`, `NAMESPACE`, `NEWS`, `vignettes/`, ...) identical to the CRAN tarball; the differences are build artefacts only (`build/`, `MD5`, built `inst/doc`, gzip-compressed `data/*.csv`/`*.txt`, extra `DESCRIPTION` fields from `R CMD build`) and repository files (`.github`, `.gitignore`, `.Rbuildignore`) |
| `vendor/phytools` | https://github.com/liamrevell/phytools (authors) | `c631d7e1410c3c2a0e8b7af6a037cdd76b3caf3b` (Version 2.5-2, "various small updates for CRAN submission") | phytools 2.5-2: all of `R/`, `man/`, `data/`, `inst/`, `NAMESPACE` identical to the CRAN tarball after line-ending normalisation (the CRAN files have CRLF, the repository LF); differs in `DESCRIPTION` build fields, `MD5`, `README.md`, `LICENSE.md` and dot files |
| `vendor/R` | https://github.com/wch/r-source (read-only mirror of R's Subversion) | `0ca901e6ddc108564131c396c8e69234c9a9d9a7` ("Tag version 4.5.2", branch `tags/R-4-5-2`) | R 4.5.2: `src/main/{RNG,random,sort,unique}.c`, `src/nmath/{qnorm,snorm,rpois,sexp}.c`, `nmath.h` byte-identical to the files the port was read from |

Clone with `git clone --recurse-submodules --shallow-submodules <repo>` or, in an existing clone,
`git submodule update --init --depth 1` (`vendor/R` is configured `shallow = true` in `.gitmodules`: about 22 MB / 6 s; the
others are full clones of a few MB).  Only `vendor/treeWAS` and `vendor/phangorn` are used by the builds; `vendor/ape`,
`vendor/phytools` and `vendor/R` are the sources the ported routines were read from (R/C code of `ape::reorder.phylo`,
`ape::drop.tip`, `phytools::fastAnc`, `phangorn::midpoint`, R's RNG, `sample`, `rpois`, `qnorm`, ...) and are never modified.
The R packages of the base image (`install.packages(...)` in `Containerfile`) come from the Posit/CRAN snapshot of the
`rocker/r-ver:4.5.2` image.  Papers and theses (PDF) are not part of the repository.

From the repository root:

```sh
podman build -t treewas-ref       -f validation/Containerfile .            # upstream R
podman build -t treewas-reference -f validation/Containerfile.reference .  # + patches (compiles phangorn, a few minutes)
podman run --rm treewas-reference cat /opt/reference-patches.txt            # patch names + sha256
```

`Containerfile.reference` is `FROM treewas-ref`: it applies `validation/patches/phangorn/*.patch` to `vendor/phangorn`
(phangorn 2.12.1) and installs it, then applies `validation/patches/treeWAS/*.patch` to a copy of the treeWAS tree and installs it, and
writes `/opt/reference-patches.txt`.  The patched treeWAS sources stay at `/opt/treeWAS-reference` (the fixture instrumentation
reads them).  The canonical copies are the patch files; `vendor/treeWAS` itself stays at the pinned upstream commit.  The patches
are modifications of treeWAS and phangorn and fall under those packages' licences (GPL >= 2).

## Regenerate fixtures

```sh
podman run --rm -v "$PWD":/work:z -w /work treewas-ref       Rscript validation/gen_fixtures.R   # -> fixtures/pipeline (~2 min)
podman run --rm -v "$PWD":/work:z -w /work treewas-reference Rscript validation/gen_fixtures.R   # -> fixtures/pipeline_reference (~4 min)
# restrict to some datasets: ... Rscript validation/gen_fixtures.R small_binary categorical
```

New datasets must first be generated with the upstream image (that writes `validation/datasets/<name>/`); the reference run
only reads them.  After a reference run remove the files that are byte-identical to upstream's (the loaders fall back; see
`FIXTURES.md`).  Component and tree/RNG fixtures: `gen_tree_fixtures.R`, `gen_rng_fixtures.R`, `gen_simulate_fixtures.R`
(upstream image).

## Differential testing

```sh
cargo build --release -p treewas-cli
validation/differential_test.sh 280 [workdir]     # N random datasets (default 140), workdir default scratch/differential
python3 validation/differential/compare.py scratch/differential/all      # re-evaluate existing results only (seconds)
```

Needs podman, both images, python3 and the release binary; not part of `cargo test`. For each of seven profiles
(`binary`, `binaryL`, `unrooted`, `multi`, `cont`, `cat`, `mixed`) `differential/gen_and_run.R` generates N/7 random datasets
deterministically (seeded by case number and profile) and runs R on them: `r_upstream.json` from the upstream image,
`r_reference.json` from the reference image, with the same inputs. `differential/compare.py` then runs the Rust CLI in
`upstream-r`, `reference-r` and `native` mode (seed 1; Rust computes its own `n.subs`, which must equal R's. Only for `upstream-r`
on multifurcating trees, where upstream R's Fitch count is random, the `n.subs` that R drew is passed to Rust) and prints, per profile, how many cases are `identical` (every score, p-value,
threshold, significant set, combined set and `n.subs` equal to a relative 1e-9), `p-ties` (all equal except p-values at tied
scores), `mismatch`, `both-error`, `R-only-error` and `Rust-only-error`, followed by the statistical comparison of `native`
with reference R (significant sets, threshold ratio) and the list of non-identical cases. The 280-case result is in the
top-level README.

## Rust tests

| test | what is compared |
|---|---|
| `tests/tree_fixtures.rs`, `tests/rng_fixtures.rs` | `read.tree`, `reorder.phylo`, `midpoint`, `drop.tip`; R's random number streams: identical |
| `tests/simulate_fixtures.rs` | the null simulation: root genomes, `n.mts`, edges, redraws, matrices: upstream *and* reference fixtures |
| `tests/pipeline_fixtures.rs` | the whole driver, every stage, for `ReferenceR` and `UpstreamR`; Native with injected draws; Native null vs reference null (KS) |
| `tests/asr_*.rs`, `tests/scores_*.rs`, `tests/significance_fixtures.rs`, `tests/rstats_fixtures.rs` | the building blocks against upstream fixtures |
| `tests/pipeline_api.rs`, `tests/simulate_cases.rs`, `crates/treewas-cli/tests/cli.rs`, `crates/treewas-py/tests/` | the public API, hand-made simulation cases (invariants, no R reference), CLI behaviour and output files, Python layer |
| `tests/simulate_bench.rs` (ignored) | timing of the null simulation |
