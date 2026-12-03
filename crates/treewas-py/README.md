# treewas (Python)

Python bindings for the Rust port of **treeWAS** (Collins & Didelot 2018),
a phylogenetic GWAS method for microbial genomes. Licence: GPL-2.0-or-later.

The package is `treewas` (import name `treewas`); the compiled module is
`treewas._treewas`, wrapped by a small pure-Python layer (input
normalisation, typed result objects, pandas helpers). Requires Python >= 3.10
and numpy; pandas is optional.

## Install (development)

```sh
cd crates/treewas-py
uv sync                      # creates .venv and builds the extension (debug)
uv run maturin develop --release --uv   # optimised build into .venv
uv run pytest
```

Wheels: `uv run maturin build --release` (abi3 wheel, works on every Python
>= 3.10). Nothing is published by this repository.

`cargo build/test/clippy --workspace` also work on the host: the
`extension-module` feature (which leaves libpython unlinked) is only switched
on by maturin through `pyproject.toml`.

## Usage

```python
import pandas as pd
import treewas

snps = pd.read_csv("snps.tsv", sep="\t", index_col=0)          # individuals x loci, 0/1/NaN
phen = pd.read_csv("phen.tsv", sep="\t", index_col=0).iloc[:, 0]  # Series indexed by individual

res = treewas.treewas(snps, phen, "tree.nwk", seed=1)
print(res.summary())

res.significant()            # DataFrame: loci significant in any test
res.to_frame()               # DataFrame: score / p-value / significant per locus and test
res["terminal"].threshold    # significance threshold of the terminal test
res["terminal"].corr_sim     # null scores (numpy array)
res.combined                 # names of the significant loci
```

Plain numpy input needs the individuals' names:

```python
res = treewas.treewas(arr, {"a": 0, "b": 1, ...}, newick_string,
                      sample_names=names, locus_names=loci, seed=1)
```

`snps` may be `bool`, integer 0/1 or float with `NaN` as missing values, in C or
Fortran order. `phen` may be a mapping, a pandas Series or a `(names, values)`
pair with numeric or string values (`None`/`NaN` = missing). Errors raise
`treewas.TreeWasError` (a `ValueError`); unreadable files raise `OSError`.
The GIL is released during the computation; `threads=` sets the rayon thread
count.

Building blocks: `fitch_n_subs`, `reconstruct_snps`, `reconstruct_phenotype`,
`simulate_snps`, `terminal_score`, `simultaneous_score`, `subsequent_score`,
`read_snps`, `read_phen`. See the docstrings (`help(treewas.treewas)`) for all
options; they mirror R's `treeWAS()` arguments with snake_case names.
