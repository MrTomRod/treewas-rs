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
  any test).
- `res.to_frame()` — pandas `DataFrame` corresponding to `loci.tsv` (score, p-value and
  significance flag per locus and test).
- `res.combined` — list of names of significant loci across all tests.
- `res[<test>]` — `TestResult` for `"terminal"`, `"simultaneous"` or `"subsequent"`, with
  `threshold`, `corr_dat`, `corr_sim` (null scores as a numpy array), `p_values`, `min_p`,
  `n_nan_sim` and `significant`.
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
`correct_prop`, `snps_reconstruction`, `snps_sim_reconstruction`, `phen_reconstruction`, `na_rm`,
`p_value`, `p_value_correct`, `p_value_by`, `seed`, `mode`, `phen_transform`, `pairwise`,
`keep_simulated`, `keep_reconstruction`, `keep_pairwise_null`, `sum_mode`, `threads`.

Arguments specific to this port:

| Argument | Values | Meaning |
|---|---|---|
| `mode` | `"native"` (default), `"reference-r"`, `"upstream-r"` | Implementation family; see [Modes](../modes.md). |
| `phen_transform` | `"none"` (default), `"rank"` | `"rank"` replaces a numeric phenotype by its average ranks (the vignette's `phen.cont.rank`). |
| `n_subs_poisson` | `float` or `None` | Draw simulated substitution counts from a zero-truncated Poisson distribution with this mean instead of `n_subs` / Fitch counts. |
| `pairwise` | `bool` (default `True`) | Run post-hoc pairwise tests for categorical phenotypes. |
| `keep_simulated`, `keep_reconstruction`, `keep_pairwise_null` | `bool` (default `False`) | Also retain simulated matrices, ancestral reconstructions, or pairwise null scores in the result (memory heavy). |
| `sum_mode` | `"fast"`, `"r80"`, or `None` | Summation mode (defaults to `"fast"` in `native` mode, `"r80"` in R modes). |
| `threads` | `int` or `None` | Rayon thread count (default: all cores). |

Run `help(treewas.treewas)` in Python for full docstrings.

## Building blocks

Lower-level functions are also exported from `treewas`:

- `fitch_n_subs`
- `reconstruct_snps`, `reconstruct_phenotype`
- `simulate_snps` (also takes `mode=`)
- `terminal_score`, `simultaneous_score`, `subsequent_score`
- `read_snps`, `read_phen`
