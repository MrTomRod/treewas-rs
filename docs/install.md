# Install

Version 1.0.0 is distributed from GitHub only (not published on crates.io or PyPI) and is built
from source.

## Requirements

- **CLI and Rust library:** Rust toolchain with edition 2024 support (Rust >= 1.88).
- **Python bindings:** Python >= 3.10, `numpy` (`pandas` optional), and
  [uv](https://docs.astral.sh/uv/) (which drives [maturin](https://www.maturin.rs)).

## Clone the repository

```sh
git clone https://github.com/MrTomRod/treewas-rs
cd treewas-rs
```

To also fetch the upstream R sources vendored under `vendor/` (only needed to rebuild the
validation containers):

```sh
git clone --recurse-submodules --shallow-submodules https://github.com/MrTomRod/treewas-rs
cd treewas-rs
```

## Command-line tool (`treewas`)

```sh
cargo build --release -p treewas-cli        # binary: target/release/treewas
cargo install --path crates/treewas-cli     # optional: installs `treewas` into ~/.cargo/bin
```

Verify the installation:

```sh
treewas --version
treewas run --help
```

### Cargo features

Apache Parquet input is enabled by default via the `parquet` Cargo feature on `treewas`,
`treewas-cli` and `treewas-py` (supporting uncompressed, Snappy, Zstd, Gzip and LZ4 files via the
`parquet` / `arrow-array` crates).

If you only read delimited text inputs (`.tsv`, `.csv`, optionally `.gz`), you can disable the
Parquet/Arrow dependencies for a text-only build:

```sh
cargo build --release -p treewas-cli --no-default-features
```

Omitting the `parquet` feature avoids compiling the Arrow/Parquet stack, which shortens clean
compile times and produces a smaller binary.

## Python bindings

The Python package (`treewas`) is built with [maturin](https://www.maturin.rs) through
[uv](https://docs.astral.sh/uv/):

```sh
cd crates/treewas-py
uv sync                                  # creates .venv, builds the extension (debug)
uv run maturin develop --release --uv    # optimised build into .venv
uv run pytest
uv run maturin build --release           # abi3 wheel for every Python >= 3.10
```

See [Python](usage/python.md) for usage and API details.

## Rust library

The library crate is `crates/treewas`. Build and open its API documentation locally:

```sh
cargo doc --workspace --no-deps --open
```

See [Rust library](usage/rust.md) for an in-memory example.
