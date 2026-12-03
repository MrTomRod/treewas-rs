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

From the repository root (needs the gitignored `ref/treeWAS` clone and `ref/vendor-src/phangorn_2.12.1.tar.gz`):

```sh
podman build -t treewas-ref       -f validation/Containerfile .            # upstream R
podman build -t treewas-reference -f validation/Containerfile.reference .  # + patches (compiles phangorn, a few minutes)
podman run --rm treewas-reference cat /opt/reference-patches.txt            # patch names + sha256
```

`Containerfile.reference` is `FROM treewas-ref`: it applies `validation/patches/phangorn/*.patch` to the phangorn 2.12.1
source and installs it, then applies `validation/patches/treeWAS/*.patch` to a copy of the treeWAS tree and installs it, and
writes `/opt/reference-patches.txt`.  The patched treeWAS sources stay at `/opt/treeWAS-reference` (the fixture instrumentation
reads them).  The patches are also commits on branch `reference-fixes` of the `ref/treeWAS` clone and in
`ref/vendor-src/phangorn-reference` (a git copy of the phangorn source); `ref/treeWAS` itself is left on upstream's `master`.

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

`validation/differential_test.sh N` runs N random datasets through both images and the Rust CLI and prints a summary table
(needs podman; not part of `cargo test`), see the script header.

## Rust tests

| test | what is compared |
|---|---|
| `tests/tree_fixtures.rs`, `tests/rng_fixtures.rs` | `read.tree`, `reorder.phylo`, `midpoint`, `drop.tip`; R's random number streams: identical |
| `tests/simulate_fixtures.rs` | the null simulation: root genomes, `n.mts`, edges, redraws, matrices: upstream *and* reference fixtures |
| `tests/pipeline_fixtures.rs` | the whole driver, every stage, for `ReferenceR` and `UpstreamR`; Native with injected draws; Native null vs reference null (KS) |
| `tests/asr_*.rs`, `tests/scores_*.rs`, `tests/significance_fixtures.rs`, `tests/rstats_fixtures.rs` | the building blocks against upstream fixtures |
