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
| `--snps` | Delimited text (`.tsv`, `.tab`, `.csv`, optionally `.gz`; delimiter inferred from extension, else sniffed) or Apache Parquet (`.parquet`, `.pq`, or `PAR1` magic bytes). **Individuals in rows, loci in columns** (matching R's `snps` orientation); first row = locus names, first column = individual ids (`--snps-id-column` selects the row id column by name or 0-based index; in Parquet, a pandas index column in file metadata is used automatically). Pass `--transpose` for loci in rows and individuals in columns. Values `0`/`1` (also `TRUE`/`FALSE`, `T`/`F`); Parquet columns may be integer, boolean, float, string or dictionary-encoded. Missing: `NA`, `NaN`, empty, `.`, `-`, `?` (and Parquet nulls / `NaN`). Any other pair of exactly two distinct values is mapped to `0`/`1` in sorted order; more than two distinct values is an error. Locus and individual names must be unique. |
| `--phen` | Delimited text (optionally `.gz`) or Parquet. Two columns `id`, value (header optional in text, detected automatically); numeric, boolean or text values, missing values as for genotypes. For multi-column files use `--phen-column` and `--phen-id-column` (header/column name or 0-based index; in Parquet, a pandas index column is used as the id column by default). Two distinct values give a binary phenotype; more than two numeric values give a continuous phenotype (override with `--phen-type discrete` or `--phen-type categorical`); more than two text values give a categorical phenotype. |
| `--tree` | Newick file (`.gz` allowed; first tree is used; branch lengths required; tip labels = individual ids; internal labels optional; polytomies allowed). An unrooted tree is midpoint-rooted; negative branch lengths are set to `0`. |

## Parquet inputs

Apache Parquet input is enabled by default via the `parquet` Cargo feature (supporting uncompressed,
Snappy, Zstd, Gzip and LZ4 compression; see [Cargo features](../install.md#cargo-features) to build
without Parquet/Arrow dependencies). Files are detected by `.parquet` / `.pq` extension or `PAR1`
header and footer magic bytes.

- **Layouts:** both wide (individuals in rows, loci in columns, default) and transposed (loci in
  rows, individuals in columns, with `--transpose`) layouts are supported.
- **ID column and pandas index:** pass `--snps-id-column` / `--phen-id-column` by column name or
  0-based index. When omitted, if the Parquet file metadata records a single physical pandas index
  column (as written by `df.to_parquet(...)`), that column is used automatically; otherwise the
  first column is used. For two-column phenotype Parquet files, the remaining non-id column is used
  as the phenotype value column; multi-column phenotype files require `--phen-column`.
- **Supported column types:**
  - *Row IDs:* string (`Utf8`, `LargeUtf8`, `Utf8View`), signed/unsigned integers (`Int8`–`Int64`,
    `UInt8`–`UInt64`), or dictionary-encoded variants. Null or duplicate IDs are an error.
  - *Genotypes:* boolean, signed/unsigned integers (`Int8`–`Int64`, `UInt8`–`UInt64`), float
    (`Float32`, `Float64`), string (`Utf8`, `LargeUtf8`, `Utf8View`), dictionary-encoded variants,
    or all-null (`Null`) columns. Values follow the same two-state mapping rules as delimited text.
  - *Phenotypes:* boolean, signed/unsigned integers, float, string, or dictionary-encoded variants.
- **Missing values:** Parquet nulls and floating-point `NaN`s are read as missing, as are the text
  missing tokens (`NA`, `NaN`, empty, `.`, `-`, `?`) inside string columns.
- **Parallel decoding:** Parquet genotype matrices are decoded in parallel directly into the
  column-major `u8` buffer using `--threads`.

!!! tip "Large genotype matrices"
    For very large genotype matrices, prefer Parquet over delimited text, with `uint8` or `bool`
    columns and `zstd` or `snappy` compression. When the number of loci greatly exceeds the number
    of individuals, storing the **smaller dimension in columns** (loci in rows, individuals in
    columns, read with `--transpose`) reduces Parquet schema metadata, file size, read time and peak
    memory compared to a wide file with hundreds of thousands of columns (see
    [Performance](../performance.md#input-reading-parquet-vs-tsv)).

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
