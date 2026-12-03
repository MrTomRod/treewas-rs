# Python

The Python package is `treewas` (import name `treewas`), built with PyO3 and maturin from
[`crates/treewas-py/`](https://github.com/MrTomRod/treewas-rs/tree/master/crates/treewas-py). It
requires Python >= 3.10 and `numpy`; `pandas` is optional. See [Install](../install.md#python-bindings)
for build commands.

## Quick start

After building the extension in `crates/treewas-py`, run on the bundled `small_binary` dataset:

```python
import pandas as pd
import treewas

d = "../../validation/datasets/small_binary/"
snps = pd.read_csv(d + "snps.tsv", sep="\t", index_col=0)             # individuals x loci, 0/1/NaN
phen = pd.read_csv(d + "phen.tsv", sep="\t", index_col=0).iloc[:, 0]   # Series indexed by individual

res = treewas.treewas(snps, phen, d + "tree.nwk", seed=1)
print(res.summary())
print(res.combined)                 # ['L0034', 'L0113', 'L0144', 'L0184', 'L0250']
print(res["terminal"].threshold)    # 0.5333333333333333
```

Output of `print(res.summary())`:

```text
treeWAS: 30 individuals, 300 loci, 3000 simulated loci, binary phenotype
  terminal: threshold 0.5333, 5 significant
  simultaneous: threshold 3, 5 significant
  subsequent: threshold 0.7402, 5 significant
  5 locus/loci significant in any test
```

## Result object

`treewas.treewas(...)` returns a `TreeWasResult`:

- `res.significant()` — pandas `DataFrame` corresponding to `significant.tsv` (loci significant in
  any test, including `q_value.<test>` columns when using `"bh"` / `"by"`).
- `res.to_frame()` — pandas `DataFrame` corresponding to `loci.tsv` (score, p-value, optional
  `<test>.q_value` for `"bh"` / `"by"`, and significance flag per locus and test).
- `res.combined` — list of names of significant loci across all tests; `res.combined_table` holds
  the structured table (`q_value` maps test name to a numpy array for `"bh"` / `"by"`, else `None`).
- `res[<test>]` — `TestResult` for `"terminal"`, `"simultaneous"` or `"subsequent"`, with
  `threshold`, `corr_dat`, `corr_sim` (null scores as a numpy array), `p_values`, `q_values`
  (numpy array for `"bh"` / `"by"`, else `None`), `min_p`, `n_nan_sim` and `significant`
  (`SignificantTable` with `q_value` and a `q_value` column in `.to_frame()` when using
  `"bh"` / `"by"`).
- `res.pairwise` — list of `PairResult` objects for categorical phenotypes, where each
  `PairwiseTest` also carries `q_values` (and `PairResult.to_frame()` adds `<test>.q_value`) for
  `"bh"` / `"by"`.
- `res.warnings`, `res.notices` — diagnostic messages (including Monte Carlo resolution and
  low-MAF warnings).
- `res.summary()` — printable summary string.

## Input formats

- `snps`: a 2-D numpy array (`bool`, integer `0`/`1`, or float with `NaN` for missing values, in C
  or Fortran order) or a pandas `DataFrame` (index = individuals, columns = loci).
- `phen`: a mapping `{individual: value}`, a pandas `Series` indexed by individual, or a
  `(names, values)` pair with numeric or string values (`None`/`NaN` for missing).
- `tree`: a Newick string or a path to a Newick file (`.gz` allowed).

Plain numpy input needs individual names via `sample_names=` (and optionally `locus_names=`):

```python
res = treewas.treewas(
    arr,
    {"a": 0, "b": 1, ...},
    newick_string,
    sample_names=names,
    locus_names=loci,
    seed=1,
)
```

Errors in input validation raise `treewas.TreeWasError` (a subclass of `ValueError`); unreadable
files raise `OSError`. The GIL is released during computation.

## Keyword arguments

Keyword arguments mirror the CLI options ([Options](options.md)) and R's `treeWAS()` arguments
([upstream wiki page 3](https://github.com/caitiecollins/treeWAS/wiki/3.-treeWAS-Function-&-Arguments))
using `snake_case` names:

`sample_names`, `locus_names`, `phen_type`, `tests`, `n_snps_sim`, `n_subs`, `n_subs_poisson`,
`poly_threshold`, `correct_prop`, `snps_reconstruction`, `snps_sim_reconstruction`,
`phen_reconstruction`, `na_rm`, `p_value`, `p_value_correct`, `p_value_by`, `seed`, `mode`,
`phen_transform`, `pairwise`, `keep_simulated`, `keep_reconstruction`, `keep_pairwise_null`,
`sum_mode`, `threads`.

`p_value_correct` accepts `"bonf"` (`"bonferroni"`), `"bh"` (`"fdr_bh"`), `"by"` (`"fdr_by"`),
`"fdr"` (R's literal branch) and `"none"` (or `False` / `None`).

Arguments specific to this port:

| Argument | Values | Meaning |
|---|---|---|
| `mode` | `"native"` (default), `"reference-r"`, `"upstream-r"` | Implementation family; see [Modes](../modes.md). |
| `phen_transform` | `"none"` (default), `"rank"` | `"rank"` replaces a numeric phenotype by its average ranks (the vignette's `phen.cont.rank`). |
| `poly_threshold` | `float` in `[0, 0.5)` (default `0.01`) | Minimum minor-allele frequency of simulated null loci (`max(1, n_tips * poly_threshold)` copies of each allele; `0.0` accepts any polymorphic locus). R's `treeWAS()` hardcodes `0.01`. Also accepted by `simulate_snps`. |
| `n_subs_poisson` | `float` or `None` | Draw simulated substitution counts from a zero-truncated Poisson distribution with this mean instead of `n_subs` / Fitch counts. |
| `pairwise` | `bool` (default `True`) | Run post-hoc pairwise tests for categorical phenotypes. |
| `keep_simulated`, `keep_reconstruction`, `keep_pairwise_null` | `bool` (default `False`) | Also retain simulated matrices, ancestral reconstructions, or pairwise null scores in the result (memory heavy). |
| `sum_mode` | `"fast"`, `"r80"`, or `None` | Summation mode (defaults to `"fast"` in `native` mode, `"r80"` in R modes). |
| `threads` | `int` or `None` | Rayon thread count , at least 1 (default: all cores); `0` raises `TreeWasError`. |

Run `help(treewas.treewas)` in Python for full docstrings.

## Building blocks

Lower-level functions are also exported from `treewas`:

- `fitch_n_subs`
- `reconstruct_snps`, `reconstruct_phenotype`
- `simulate_snps` (also takes `mode=`, `poisson_mean=`, `poly_threshold=`; with `seed=None` it draws a fresh random seed, reported as `result.seed`)
- `terminal_score`, `simultaneous_score`, `subsequent_score`
- `read_snps(path, *, transpose=False, delimiter=None, id_column=None)` and
  `read_phen(path, *, column=None, id_column=None, delimiter=None, header=None)` — accept
  TSV/CSV (optionally `.gz`) and Apache Parquet (`.parquet`, `.pq`, or `PAR1` magic bytes);
  `id_column` accepts a column name or 0-based index (default: pandas index column in Parquet,
  else the first column).
