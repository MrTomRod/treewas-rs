# treewas (Python)

Python bindings for the Rust port of **treeWAS** (Collins & Didelot 2018),
a phylogenetic GWAS method for microbial genomes. Licence: GPL-3.0-or-later (a derivative work of treeWAS by Caitlin Collins and Xavier Didelot; see `NOTICE`; not affiliated with or endorsed by the treeWAS authors; please cite Collins & Didelot 2018, doi:10.1371/journal.pcbi.1005958).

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
res.to_frame()               # DataFrame: score / p-value (/ q-value for bh/by) / significant per locus and test
res["terminal"].threshold    # significance threshold of the terminal test
res["terminal"].corr_sim     # null scores (numpy array)
res.combined                 # names of the significant loci
```

Options mirror the CLI and R's `treeWAS()` arguments (snake_case). Those specific to this port:

| argument | values | meaning |
|---|---|---|
| `mode` | `"native"` (default), `"reference-r"`, `"upstream-r"` | `native`: same method as R, Rust random generator (any non-negative integer `seed`, results independent of `threads`), Monte-Carlo p-values. `reference-r`: bit-reproducible against treeWAS + phangorn with the patches in `validation/patches` (32-bit `seed`). `upstream-r`: additionally replays the bugs of the unpatched package. See [Modes](https://mrtomrod.github.io/treewas-rs/modes/). |
| `phen_transform` | `"none"` (default), `"rank"` | `"rank"` replaces a numeric phenotype by its average ranks (the vignette's `phen.cont.rank`); upstream R always used dense ranks for numeric phenotypes with more than two values, which only `mode="upstream-r"` still does. |
| `poly_threshold` | float in `[0, 0.5)` (default `0.01`) | Minimum minor-allele frequency of simulated null loci (`max(1, n_tips * poly_threshold)` copies of each allele; `0` accepts any polymorphic locus). R's `treeWAS()` hardcodes `0.01` in `snp.sim()`. Also accepted by `simulate_snps`. |
| `p_value_correct` | `"bonf"` (default), `"bh"` / `"fdr_bh"`, `"by"` / `"fdr_by"`, `"fdr"`, `"none"` / `False` | Extends R's `"bonf"` / `"fdr"` / `FALSE` with Benjamini–Hochberg (`"bh"`) and Benjamini–Yekutieli (`"by"`) step-up FDR control (populating `q_values` / `q_value` on results). |

```python
res = treewas.treewas(snps, phen, "tree.nwk", seed=1, mode="reference-r", phen_transform="none")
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
`simulate_snps` (also takes `mode=`, `poisson_mean=`, `poly_threshold=`), `terminal_score`,
`simultaneous_score`, `subsequent_score`, `read_snps` (TSV/CSV/Parquet, with `transpose=` and
`id_column=`), `read_phen` (TSV/CSV/Parquet). See the docstrings (`help(treewas.treewas)`) and the
[Python documentation](https://mrtomrod.github.io/treewas-rs/usage/python/) for all options.
