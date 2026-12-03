# Inputs

`treewas run` requires three inputs: a binary genotype matrix (`--snps`), a phenotype table
(`--phen`) and a phylogenetic tree (`--tree`). Unlike the R package, tree building from SNPs is
not ported, so a tree must always be supplied.

For general data-preparation advice (including removing redundant columns of biallelic loci and
inspecting skewed continuous phenotypes), see the upstream wiki page
[2. Data & Data Cleaning](https://github.com/caitiecollins/treeWAS/wiki/2.-Data-&-Data-Cleaning).

## File formats

| Input | Format |
|---|---|
| `--snps` | Delimited text (`.tsv`, `.tab`, `.csv`, optionally `.gz`; delimiter inferred from extension, else sniffed). **Individuals in rows, loci in columns** (matching R's `snps` orientation); first row = locus names, first column = individual ids. Pass `--transpose` for loci in rows and individuals in columns. Values `0`/`1` (also `TRUE`/`FALSE`, `T`/`F`); missing: `NA`, `NaN`, empty, `.`, `-`, `?`. Any other pair of exactly two distinct tokens is mapped to `0`/`1` in sorted order; more than two tokens is an error. Locus and individual names must be unique. |
| `--phen` | Two columns `id`, value (header optional, detected automatically); numeric or text values, missing tokens as for genotypes. For multi-column files use `--phen-column` and `--phen-id-column` (header name or 0-based index). Two distinct values give a binary phenotype; more than two numeric values give a continuous phenotype (override with `--phen-type discrete` or `--phen-type categorical`); more than two text values give a categorical phenotype. |
| `--tree` | Newick file (`.gz` allowed; first tree is used; branch lengths required; tip labels = individual ids; internal labels optional; polytomies allowed). An unrooted tree is midpoint-rooted; negative branch lengths are set to `0`. |

## Matching and cleaning

- Individuals are matched across `--snps`, `--phen` and `--tree` by id, so row order and tip order
  may differ.
- A tree tip without data, or data without a matching tree tip, is an error.
- Individuals with a missing phenotype, or with a missing genotype at every locus, are dropped
  (recorded in `summary.json`).
- Loci that are missing in every individual, or (by default) in more than 75% of individuals
  (pass `--no-na-rm` to keep them), are removed.
- Remaining missing genotypes are handled inside the method (see
  [Kept as in R although questionable](../differences.md#kept-as-in-r-although-questionable)).
- For skewed continuous phenotypes or phenotypes with outliers, pass `--phen-transform rank` to
  replace numeric values by their average ranks (matching `phen.cont.rank` in the upstream
  vignette/wiki).
