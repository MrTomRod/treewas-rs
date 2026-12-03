# Validation against the R reference

The Rust port is checked against golden fixtures produced by the original R
code (R 4.5.2, ape 5.8-1, phangorn 2.12.1, phytools 2.5-2, treeWAS 1.0)
running in a container. R is *not* needed on the host.

## Build the image

From the repository root (needs `ref/treeWAS`, which is gitignored):

```sh
podman build -t treewas-ref -f validation/Containerfile .
```

## Regenerate fixtures

Every generator is run from the repository root with the repository mounted
at `/work`:

```sh
run() { podman run --rm -v "$PWD":/work:z -w /work treewas-ref Rscript "$1"; }
run validation/gen_tree_fixtures.R   # -> crates/treewas/tests/fixtures/tree/cases.json
run validation/gen_rng_fixtures.R    # -> crates/treewas/tests/fixtures/rng/cases.json
```

Fixtures are committed; regenerate only when the reference versions or the
generators change. Then `cargo test` compares the Rust code against them:

| test                        | what is compared                                                                  |
|-----------------------------|-----------------------------------------------------------------------------------|
| `tests/tree_fixtures.rs`    | `read.tree`, `reorder.phylo(,"pruningwise")`, treeWAS preprocessing (`midpoint`), `drop.tip`: edge matrix identical, lengths to 1e-12 |
| `tests/rng_fixtures.rs`     | `runif`, `sample.int` (all variants), weighted sampling, `rnorm`/`rexp`, `rpois`: bit-identical |

`build.log` (container build output) is gitignored.
