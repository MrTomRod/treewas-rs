# Options

All CLI options belong to the `treewas run` subcommand (`treewas run --help` prints the same list).
Where an option corresponds directly to an argument of R's `treeWAS()` function, the R name is
listed in the **R argument** column so you can consult the upstream wiki page
[3. treeWAS Function & Arguments](https://github.com/caitiecollins/treeWAS/wiki/3.-treeWAS-Function-&-Arguments)
for R semantics.

## Inputs and output

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--snps <PATH>` | `snps` | Genotype matrix: TSV/CSV (optionally `.gz`) or Apache Parquet (`.parquet`, `.pq`, or `PAR1` magic bytes). Required. | — |
| `--phen <PATH>` | `phen` | Phenotype table: TSV/CSV (optionally `.gz`) or Parquet. Required. | — |
| `--tree <PATH>` | `tree` | Newick tree whose tip labels match individual ids. Required. | — |
| `--out <PATH>` | — | Output directory (ends with `/` or exists) or file prefix. Required. | — |
| `--transpose` | — | Genotype file has loci in rows and individuals in columns. | off |
| `--snps-id-column <COL>` | — | Genotype row id column (header/column name or 0-based index). | pandas index in Parquet, else first column |
| `--phen-column <COL>` | — | Phenotype column in multi-column files (header/column name or 0-based index). | second column |
| `--phen-id-column <COL>` | — | Phenotype id column (header/column name or 0-based index). | pandas index in Parquet, else first column |
| `--no-na-rm` | `na.rm = FALSE` | Keep loci with more than 75% missing values. | off (remove > 75% NA) |
| `--write-null` | — | Also write `null_scores.tsv` containing the null score vectors. | off |
| `-q`, `--quiet` | — | Print only warnings and errors on stderr. | off |

## Phenotype

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--phen-type <TYPE>` | `phen.type` | Override inferred phenotype type: `discrete`, `continuous`, or `categorical`. | inferred |
| `--phen-transform <KIND>` | — | Transform a numeric phenotype before analysis: `none` or `rank` (average ranks, matching the vignette's `phen.cont.rank`). | `none` |
| `--no-pairwise` | — | Skip the pairwise post-hoc tests for categorical phenotypes. | off |

## Tests and null simulation

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--test <TESTS>` | `test` | Comma-separated tests to run: `terminal`, `simultaneous`, `subsequent`. | all three |
| `--n-snps-sim <N>` | `n.snps.sim` | Number of simulated null loci. | `10 x` analysed loci |
| `--n-subs <FILE>` | `n.subs` | File with substitution-count weights (whitespace/comma-separated counts for 1, 2, ... substitutions). As in R's `treeWAS()`, a single number is a one-class distribution (every locus gets 1 substitution). | Fitch parsimony of real loci |
| `--n-subs-poisson <MEAN>` | — | Draw substitutions per simulated locus from a zero-truncated Poisson distribution with this mean instead of Fitch counts (not an R `treeWAS()` option). | off |
| `--poly-threshold <FRACTION>` | — | Minimum minor-allele frequency of simulated null loci, in `[0, 0.5)`. Simulated loci need at least `max(1, n_tips * poly_threshold)` copies of each allele (`0` accepts any polymorphic locus). R's `treeWAS()` hardcodes `polyThres = 0.01` in `snp.sim()`. See [Configurable null polymorphism threshold](../differences.md#configurable-null-polymorphism-threshold). | `0.01` |
| `--correct-prop` | `correct.prop` | Use marginal-corrected (phi) terminal and subsequent scores. | off |

## Ancestral state reconstruction

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--snps-reconstruction <METHOD>` | `snps.reconstruction` | Reconstruction of real loci: `parsimony` (ACCTRAN) or `ml`. | `parsimony` |
| `--snps-sim-reconstruction <METHOD>` | `snps.sim.reconstruction` | Reconstruction of simulated loci: `parsimony` or `ml`. | `parsimony` |
| `--phen-reconstruction <METHOD>` | `phen.reconstruction` | Reconstruction of the phenotype: `parsimony` or `ml`. A continuous phenotype is always reconstructed by maximum likelihood (`fastAnc`), as in R. | `parsimony` |

## Significance

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--p-value <P>` | `p.value` | Nominal significance level (or FDR q-value level for `bh` / `by`). | `0.01` |
| `--p-value-correct <METHOD>` | `p.value.correct` | Multiple-testing correction: `bonf`, `bh` (Benjamini–Hochberg), `by` (Benjamini–Yekutieli), `fdr` (R's literal branch; see [note](../differences.md#kept-as-in-r-although-questionable)), or `none`. See [Step-up FDR corrections](../differences.md#step-up-fdr-corrections-bh-by). | `bonf` |
| `--p-value-by <METHOD>` | `p.value.by` | Threshold from empirical quantiles (`count`) or kernel density (`density`) of null scores (ignored for `bh` / `by`, with a notice if `density` is given). | `count` |

## Execution and modes

| Option | R argument | Meaning | Default |
|---|---|---|---|
| `--seed <SEED>` | `seed` | RNG seed (any `u64` in `native` mode; an `i32` in `reference-r` / `upstream-r`). If omitted, a seed is drawn and reported in `summary.json` and stderr. | random |
| `--threads <N>` | — | Number of worker threads, at least 1 (`0` is an error; used for both computation and parallel Parquet input decoding). | all cores |
| `--mode <MODE>` | — | Implementation family: `native`, `reference-r`, or `upstream-r` (see [Modes](../modes.md)). | `native` |
| `--sum-mode <MODE>` | — | Summation mode: `fast` (double-double) or `r80` (R's 80-bit `long double` emulation). | `fast` (`native`), `r80` (R modes) |
