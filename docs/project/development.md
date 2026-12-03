# Development

## Repository layout

```text
crates/treewas/        library crate `treewas`
  src/pipeline/        the driver (port of treeWAS(): cleaning, phenotype typing, simulation, scoring, pairwise tests)
  src/asr/             ancestral state reconstruction (Fitch counts, ACCTRAN, discrete ML, continuous)
  src/simulate.rs      null simulation (R-compatible plan and native plan)
  src/scores.rs        the three association scores
  src/significance.rs  thresholds, p-values, result tables
  src/tree.rs, newick.rs, tree/midpoint.rs   ape-compatible phylogeny, reorder, drop.tip, midpoint, Newick
  src/rng.rs, native_rng.rs                  R's Mersenne Twister / sample(); the native ChaCha8 streams
  src/rstats.rs        R-compatible statistics (quantile, ecdf, chisq.test, 80-bit sums, ...)
  src/data.rs, io.rs   SnpMatrix, Phenotype, readers
  tests/               unit, fixture and API tests; tests/fixtures/ golden files from R (about 12 MB + reference set)
crates/treewas-cli/    binary `treewas` (clap)
crates/treewas-py/     Python bindings (PyO3; maturin; pure-Python layer in python/treewas)
docs/                  Zensical documentation source
validation/            container files, R fixture generators, datasets, patches, differential test; README.md, FIXTURES.md
vendor/                git submodules: pristine upstream treeWAS, phangorn, ape, phytools, R at pinned versions
```

## Build, test and lint

```sh
cargo test --workspace --release              # unit, fixture, API and CLI tests (a few seconds to a minute)
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --check
cargo doc --workspace --no-deps               # warning-free
cd crates/treewas-py && uv run pytest         # Python tests (after `uv run maturin develop --release --uv`)
```

`cargo build`, `cargo test` and `cargo clippy --workspace` work directly on the host: the
`extension-module` feature of `treewas-py` (which leaves `libpython` unlinked) is enabled only by
maturin through `pyproject.toml`.

Two tests are ignored by default: a timing benchmark of the simulation and a heavier statistical
comparison of `native` null distributions with reference R over many seeds.

```sh
cargo test --release -p treewas --test simulate_bench -- --ignored --nocapture
cargo test --release -p treewas --test pipeline_fixtures -- --ignored native_null
```

## Validation fixtures and containers

Instructions for building the R validation containers, regenerating fixtures and running the
differential test are in
[`validation/README.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/README.md).
Fixture format and R quirks are documented in
[`validation/FIXTURES.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/FIXTURES.md).

## Documentation

This site is built with [Zensical](https://zensical.org/) from `docs/` and `zensical.toml`:

```sh
uvx zensical serve                    # live preview
uvx zensical build --clean --strict   # what CI runs: warnings and broken links fail the build
```

The GitHub Actions workflow
[`.github/workflows/pages.yml`](https://github.com/MrTomRod/treewas-rs/blob/master/.github/workflows/pages.yml)
builds and deploys the site to GitHub Pages on pushes to `master`.
