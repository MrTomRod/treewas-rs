# treewas-rs

A Rust implementation of **treeWAS**, the phylogenetic genome-wide association method for microbes of
Collins & Didelot, with a command line tool and Python bindings.

treeWAS tests every locus for association with a phenotype while accounting for the population structure given by a
phylogeny. It computes three association scores from ancestral state reconstructions on the tree and compares them with a
null distribution obtained by simulating loci on the same tree. This repository reimplements the computation of the R
package for a user-supplied tree: genotype matrix, phenotype and Newick tree in, scores, thresholds, p-values and
significant loci out. Parsimony and maximum-likelihood reconstruction, binary, continuous, discrete and categorical
phenotypes, and all three tests are supported. Tree building, plots and the simulation of associated data are not (see
[Not ported](#not-ported)).

* **Status:** functionally complete and validated against the R package (see [Validation](#validation)); version 1.0.0,
  not published to crates.io or PyPI.
* **How it was written:** the code, tests and documentation in this repository were written largely by an LLM
  (Claude) under human direction, using the R package as an oracle. Correctness rests on the comparisons described
  under [Validation](#validation), not on line-by-line human review.
* **Licence:** GPL-3.0-or-later; see [Licence and attribution](#licence-and-attribution), [`LICENSE`](LICENSE) and
  [`NOTICE`](NOTICE).

## Attribution and citation

**treewas-rs is a derivative work: a port to Rust of the R package treeWAS.** The method and the original implementation
are by **Caitlin Collins** and **Xavier Didelot**:

* Collins C, Didelot X (2018). A phylogenetic method to perform genome-wide association studies in microbes that accounts
  for population structure and recombination. *PLoS Computational Biology* 14(2): e1005958.
  [doi:10.1371/journal.pcbi.1005958](https://doi.org/10.1371/journal.pcbi.1005958)
* Original R package (Copyright (C) 2017 Caitlin Collins; GPL): <https://github.com/caitiecollins/treeWAS>
  (this repository is validated against commit `f44fe94`, vendored as the submodule `vendor/treeWAS`).
* Collins C (2019). *A phylogenetic method to perform genome-wide association studies in microbes.* PhD thesis, Imperial
  College London. [doi:10.25560/80091](https://doi.org/10.25560/80091)
  (<http://spiral.imperial.ac.uk/handle/10044/1/80091>).

Algorithms were also ported from **phangorn** (Klaus Schliep et al.), **ape** (Emmanuel Paradis et al.), **phytools**
(Liam J. Revell) and from the sources of **R** itself (R Core Team): see [`NOTICE`](NOTICE) for authors and licences. Their
sources, at the exact versions the port was validated against, are vendored as pristine git submodules in `vendor/`
(see [`validation/README.md`](validation/README.md) for the pinned commits). Originals:
[phangorn](https://github.com/KlausVigo/phangorn) (the submodule is the read-only CRAN mirror of release 2.12.1),
[ape](https://github.com/emmanuelparadis/ape), [phytools](https://github.com/liamrevell/phytools),
[R](https://www.r-project.org/) (git mirror of the sources: <https://github.com/wch/r-source>).

This project was inspired by an earlier Python implementation, **treeWASpy** by Fabian Gribi
(<https://github.com/fgribi/treeWASpy>); no code was taken from it.

Fixes to upstream behaviour are maintained as patches in [`validation/patches/`](validation/patches/) and are being offered
upstream.

**Patched versions (pending upstream).** The fixes of [`validation/patches/`](validation/patches/) are also available as
branches of the maintainer's forks, kept separate from the upstream sources listed above:
[treeWAS `reference-fixes`](https://github.com/MrTomRod/treeWAS/tree/reference-fixes) (11 commits on upstream `f44fe94`) and
[phangorn `reference-fixes`](https://github.com/MrTomRod/phangorn/tree/reference-fixes) (4 commits on upstream tag `v2.12.1`; the reference applies only 0001 and 0003).
`validation/patches/` remains the canonical copy used to build the reference image.

**If you use this software, please cite Collins & Didelot (2018):**

```bibtex
@article{collins_phylogenetic_2018,
  title   = {A phylogenetic method to perform genome-wide association studies in microbes that accounts for population structure and recombination},
  author  = {Collins, Caitlin and Didelot, Xavier},
  journal = {PLOS Computational Biology},
  volume  = {14},
  number  = {2},
  pages   = {e1005958},
  year    = {2018},
  month   = feb,
  issn    = {1553-7358},
  doi     = {10.1371/journal.pcbi.1005958},
}
```

**This project is not affiliated with, sponsored by, or endorsed by the authors of treeWAS.** It comes with no warranty (see
the GNU General Public License, sections 15 and 16, in [`LICENSE`](LICENSE)); differences from the original behaviour are
documented under [Differences from upstream R treeWAS](#differences-from-upstream-r-treewas).

## Contents

0. [Attribution and citation](#attribution-and-citation) 1. [Install](#install) 2. [Quick start (CLI)](#quick-start-cli) 3. [Python](#python-quick-start) 4. [Method](#the-method-in-brief)
5. [Modes](#modes) 6. [Differences from upstream R](#differences-from-upstream-r-treewas)
7. [Validation](#validation) 8. [Performance](#performance) 9. [Layout and development](#repository-layout)

## Install

Clone with `git clone --recurse-submodules --shallow-submodules` (the submodules under `vendor/` are only needed for validation).
Needs a Rust toolchain (edition 2024, Rust >= 1.88).

```sh
cargo build --release -p treewas-cli        # binary: target/release/treewas
cargo install --path crates/treewas-cli     # optional: installs `treewas` into ~/.cargo/bin
```

Apache Parquet input is enabled by default via the `parquet` Cargo feature (supporting uncompressed, snappy, zstd, gzip and lz4 files); pass `--no-default-features` to build without Parquet/Arrow dependencies.

The library crate is `crates/treewas` (API documentation: `cargo doc --workspace --no-deps --open`).

Python bindings (Python >= 3.10, numpy; pandas optional), built with [maturin](https://www.maturin.rs) through
[uv](https://docs.astral.sh/uv/):

```sh
cd crates/treewas-py
uv sync                                  # creates .venv, builds the extension (debug)
uv run maturin develop --release --uv    # optimised build into .venv
uv run pytest
uv run maturin build --release           # abi3 wheel for every Python >= 3.10
```

## Quick start (CLI)

The repository contains the inputs of a small simulated data set: 30 individuals, 300 loci, five loci associated with a
binary phenotype (`L0034 L0113 L0144 L0184 L0250`).

```sh
target/release/treewas run \
    --snps  validation/datasets/small_binary/snps.tsv \
    --phen  validation/datasets/small_binary/phen.tsv \
    --tree  validation/datasets/small_binary/tree.nwk \
    --out   results/ --seed 1
```

Log output (stderr; `-q` shows warnings and errors only):

```
[... INFO ] 30 individuals x 300 loci, 30 tree tips
[... INFO ] 30 individuals, 300 loci after cleaning; phenotype: Binary
[... INFO ] planning the simulation of 3000 null loci
[... INFO ] scoring 300 real loci
[... INFO ] scoring 3000 simulated loci
[... INFO ] seed 1 (Native mode)
[... INFO ] terminal: threshold 0.5333, 5 significant locus/loci
[... INFO ] simultaneous: threshold 3.0000, 5 significant locus/loci
[... INFO ] subsequent: threshold 0.7402, 5 significant locus/loci
[... INFO ] 5 locus/loci significant in at least one test; results in results/  (0.0s)
```

`results/significant.tsv`:

```
name   locus  score.terminal  score.simultaneous  score.subsequent    p.value.terminal       p.value.simultaneous   p.value.subsequent     G1P1  G0P0  G1P0  G0P1
L0034  34     1               7.5                 0.896551724137931   0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  11    19    0     0
L0113  113    1               7.5                 0.896551724137931   0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  11    19    0     0
L0144  144    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
L0184  184    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
L0250  250    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
```

(columns aligned here for display; the file is tab separated). The same run with `--mode reference-r` gives the thresholds
2.9500, 0.7299 and 0.5933 for the simultaneous, subsequent and terminal test and the same five loci: the null distributions
differ because the random numbers differ (see [Modes](#modes)).

### Inputs

| input | format |
|---|---|
| `--snps` | Delimited text (`.tsv`, `.tab`, `.csv`, optionally `.gz`; delimiter from the extension, else sniffed) or Apache Parquet (`.parquet`, `.pq`, or `PAR1` magic bytes). **Individuals in rows, loci in columns** (R's `snps` orientation); first row = locus names, first column = individual ids (`--snps-id-column` by name or 0-based index; in Parquet, a pandas index column in file metadata is used automatically). `--transpose` for the opposite orientation. Values `0`/`1` (also `TRUE`/`FALSE`, `T`/`F`); Parquet columns may be integer, boolean, float, string or dictionary-encoded. Missing: `NA`, `NaN`, empty, `.`, `-`, `?` (and Parquet nulls / `NaN`). Any other pair of exactly two distinct values is mapped to 0/1 in sorted order; more than two distinct values is an error. Locus and individual names must be unique. |
| `--phen` | Delimited text (optionally `.gz`) or Parquet. Two columns `id`, value (header optional in text, detected automatically); numeric, boolean or text values, missing as for genotypes. For multi-column files use `--phen-column` / `--phen-id-column` (header/column name or 0-based index; in Parquet, a pandas index column is used as the id column by default). Two distinct values: binary; more than two numeric values: continuous (or `--phen-type discrete`/`categorical`); more than two text values: categorical. |
| `--tree` | Newick file (first tree is used; branch lengths required; tip labels = individual ids; internal labels optional; polytomies allowed). An unrooted tree is midpoint-rooted; negative branch lengths are set to 0. |

For very large genotype matrices, prefer Parquet over delimited text (genotypes are decoded in parallel directly into the column-major `u8` buffer) with `uint8` or `bool` columns and zstd/snappy compression. When the number of loci greatly exceeds the number of individuals, storing the **smaller dimension in columns** (loci in rows, individuals in columns, read with `--transpose`) reduces Parquet schema metadata, file size, read time and peak memory compared to a wide file with hundreds of thousands of columns.

Individuals are matched by id, so row order and tip order may differ. Individuals with a missing phenotype or with a
missing genotype at every locus are dropped (with a note in `summary.json`); loci that are missing everywhere, or (default)
in more than 75 % of the individuals (`--no-na-rm` to keep them), are removed. Missing genotypes are handled by
the method (see [kept as in R](#kept-as-in-r-although-questionable)). A tree tip without data, or data without a tip,
is an error.

### Output files (in `--out`)

`--out results/` (trailing `/`, or an existing directory) writes into that directory; any other value is a file prefix
(`--out run1` writes `run1.loci.tsv`, ...). All tables are tab separated, missing values are `NA`.

| file | content |
|---|---|
| `loci.tsv` | One row per analysed locus. Columns: `locus`, `index` (1-based position among the analysed loci), then for each test run `<test>.score`, `<test>.p_value`, `<test>.q_value` (only with `--p-value-correct bh`/`by`), `<test>.significant` (0/1; `abs(score) > threshold`), and `significant_any`. |
| `significant.tsv` | Loci significant in at least one test (the table of R's `write.treeWAS`). Columns: `name`, `locus`, `score.<test>`, `p.value.<test>`, `q.value.<test>` (only with `--p-value-correct bh`/`by`; `NA` where the locus is not significant in that test), then, for binary phenotypes, the contingency counts `G1P1 G0P0 G1P0 G0P1` (genotype / phenotype), for categorical phenotypes `G0P<level>`, `G1P<level>` per level. |
| `summary.json` | Version, settings actually used (mode, seed, tests, options), data summary (counts, removed individuals/loci, the `n.subs` distribution, phenotype kind), threshold, minimum p-value and significant loci per test, combined significant loci, pairwise summary, warnings, notices, and the list of files written. |
| `tree.nwk` | The processed tree (midpoint-rooted if needed, individuals without data removed, negative lengths zeroed, internal nodes named `NODE_<id>`). |
| `phen_rec.tsv` | `node`, `value`: reconstructed phenotype at every tip and internal node (only if the simultaneous or subsequent test ran). |
| `null_scores.tsv` | With `--write-null`: `index`, then one column of null scores per test. |
| `pairwise.<k>.<a>_<b>.tsv` | Categorical phenotypes only (unless `--no-pairwise`): post-hoc test of each pair of levels on the significant loci. Columns: `locus`, `index`, `pw.sig` (number of tests significant for this pair), `<test>.score/.p_value/.significant` per test, and the contingency counts of the pair. |

Scores are signed: a positive sign means that allele 1 goes with the higher phenotype value, a negative sign the opposite.
The scores are described in [The method in brief](#the-method-in-brief); p-values in
[Differences](#deliberate-differences-in-native-mode).

Common options (all in `treewas run --help`):

| option | meaning | default |
|---|---|---|
| `--test` | tests to run (`terminal`, `simultaneous`, `subsequent`) | all three |
| `--n-snps-sim N` | number of simulated loci | 10 x number of loci |
| `--n-subs FILE` / `--n-subs-poisson MEAN` | distribution of substitutions per simulated locus | Fitch parsimony of the real loci |
| `--poly-threshold FRACTION` | minimum minor-allele frequency of simulated null loci, in `[0, 0.5)` (`0` = any polymorphic locus) | `0.01` |
| `--p-value`, `--p-value-correct`, `--p-value-by` | level (q-value level for `bh`/`by`), `bonf`/`bh`/`by`/`fdr`/`none`, `count`/`density` | `0.01`, `bonf`, `count` |
| `--snps-reconstruction`, `--snps-sim-reconstruction`, `--phen-reconstruction` | `parsimony` (ACCTRAN) or `ml` | `parsimony` |
| `--correct-prop` | marginal-corrected terminal and subsequent scores | off |
| `--phen-transform rank` | replace a numeric phenotype by its average ranks (the vignette's `phen.cont.rank`) | `none` |
| `--seed`, `--threads` | RNG seed (random seed is drawn and reported if omitted); worker threads | all cores |
| `--mode` | `native`, `reference-r`, `upstream-r` | `native` |
| `--sum-mode` | `fast` or `r80` (R's 80-bit sums) | `fast` (native), `r80` (R modes) |

## Python quick start

After the build above, in `crates/treewas-py` (verified output on the same data set):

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

```
treeWAS: 30 individuals, 300 loci, 3000 simulated loci, binary phenotype
  terminal: threshold 0.5333, 5 significant
  simultaneous: threshold 3, 5 significant
  subsequent: threshold 0.7402, 5 significant
  5 locus/loci significant in any test
```

`res.significant()` and `res.to_frame()` return pandas DataFrames corresponding to `significant.tsv` and `loci.tsv`; `res[<test>].corr_sim` holds the null scores. The keyword arguments mirror the CLI options (`mode=`,
`phen_transform=`, `tests=`, `n_snps_sim=`, `p_value_correct=`, ...). See [`crates/treewas-py/README.md`](crates/treewas-py/README.md).

Rust library: the crate-level documentation of `treewas` (`cargo doc --open`) has a complete in-memory example
(`SnpMatrix`, `Phenotype`, `Tree`, `treewas::pipeline::treewas`).

## The method in brief

Given a tree, a binary (or continuous, or categorical) phenotype and a genotype matrix (details: Collins & Didelot 2018):

1. **Ancestral states.** Genotypes of every locus and the phenotype are reconstructed at the internal nodes
   (parsimony with ACCTRAN by default, or maximum likelihood; continuous phenotypes by Brownian-motion ML).
2. **Three association scores per locus.**
   *Terminal*: association of genotype and phenotype across the tips only (score 1).
   *Simultaneous*: sums over the branches on which genotype and phenotype change together, with sign for the direction
   (score 2).
   *Subsequent*: measures how much of the tree (in branch length) genotype and phenotype spend in the same state after
   changes (score 3).
   Scores are signed (see above).
3. **Null distribution.** `10 x` as many loci as in the data are simulated on the same tree: a root state, a number of
   substitutions per locus drawn in proportion to the Fitch parsimony counts of the real loci, substitutions placed on
   branches with probability proportional to branch length. Simulated loci are scored like real ones (and get the missing
   data pattern of the real loci).
4. **Threshold.** By default (`--p-value-correct bonf`), the threshold for each test is the `1 - p/L` quantile of the
   absolute null scores (`p` = `--p-value`, `L` = number of loci: Bonferroni over loci), and a locus is significant if
   the absolute value of its score exceeds the threshold. With `--p-value-correct bh` or `by`, step-up FDR control is
   applied directly to the per-locus p-values at level `q <= p` (see
   [Step-up FDR corrections](#step-up-fdr-corrections-bh-by)). A locus can be significant in one test and not in
   another; `combined` is the union.

## Modes

The computation is one pipeline in which a few components can be swapped. The option `--mode` (`mode=` in Python,
`TreeWasOptions::mode` in Rust) chooses the set:

| mode | guarantee | use it for |
|---|---|---|
| `native` (default) | Same statistical method as reference R, implemented the natural Rust way. Not bit-comparable with R. | Analyses. Fast, results independent of the number of threads, fixed bugs, Monte-Carlo p-values. |
| `reference-r` | For the same inputs and `--seed` (a 32-bit integer) it reproduces **reference R** bit for bit: simulated loci, scores, thresholds, p-values, significant sets (continuous phenotypes: see [limitations](#known-limitations)). | Checking the port against R; getting R's exact numbers from a corrected R. |
| `upstream-r` | Additionally replays the known bugs of the unpatched package, so it reproduces **upstream R** wherever upstream R runs. | Comparing with published results obtained with the unpatched package. |

Terms used throughout:

* **upstream R**: the published `treeWAS` 1.0 (commit `f44fe94`) with `phangorn` 2.12.1, `ape` 5.8-1, `phytools` 2.5-2, R 4.5.2,
  unmodified (container image `treewas-ref`).
* **reference R**: the same with the patches in [`validation/patches/`](validation/patches/README.md) applied to treeWAS
  and phangorn (container image `treewas-reference`). Every bug the port fixes has a patch, so that the fixed behaviour is
  validated against R and not only against itself.

Components by mode (from the code, see `treewas::pipeline::Mode`):

| component | `native` | `reference-r` | `upstream-r` |
|---|---|---|---|
| random draws | ChaCha8, independent stream per locus and stage, any `u64` seed, independent of the thread count | R's Mersenne Twister with R's draw order and reseeding points (`i32` seed) | as `reference-r` |
| null simulation | `NullSimulation::plan_native` (per-locus streams; parallel) | `NullSimulation::plan` (R's sequential stream) | `plan`, with R's invalid edge order |
| score sums | double-double accumulator (correctly rounded) | R's 80-bit `colSums` emulated | as `reference-r` |
| p-values | Monte-Carlo `(1 + #{null >= score}) / (n_null + 1)` with tie tolerance | `1 - ecdf` (R's) | as `reference-r` |
| numeric phenotype with more than 2 values | as given | as given | replaced by dense ranks (R bug) |
| ambiguous ACCTRAN states | one rule for real and simulated loci | same | numeric for real, logical for simulated loci; asymmetric NA rule |
| polytomies (Fitch count, ACCTRAN) | exact n-ary rule | exact n-ary rule | R's: random resolution, edge-pair traversal |
| NA mask when all loci have the same number of NAs | intended pattern | intended pattern | R's scrambled pattern |
| categorical: constant locus / NaN null scores | score 0 / dropped | score 0 / dropped | error |
| categorical pairwise step | aligned, loci by position | same | R's bugs |
| continuous reconstruction (`fastAnc`) | the same O(n) algorithm in all modes: equal to R to about 1e-12, not bit-identical | | |
| ties in discrete ML reconstruction | first maximum in all modes (upstream's random tie breaking is not replayed) | | |

`native` and the R modes share all downstream code (reconstruction, scores, thresholds). Fed with the same simulated loci
`native` reproduces reference R exactly (apart from the p-value definition and summation); only the random draws of the
null differ, so its thresholds fluctuate around R's by the usual Monte-Carlo error (see
[Validation](#validation)).

## Differences from upstream R treeWAS

### Upstream bugs fixed (native and reference-r; `upstream-r` replays them)

Patch files are in `validation/patches/treeWAS/` and `validation/patches/phangorn/`. "Can change" lists the results that
differ from upstream R.

| # | Symptom in upstream R | Patch | Can change |
|---|---|---|---|
| 1 | Ambiguous ancestral states: `as.logical()` turns every fraction into 1 for simulated (logical) loci but not for real (numeric) ones; `{1,NA}` gives 1/2 but `{0,NA}` gives 0, `{0,1,NA}` gives 1/3; ML branch with logical input depends on which states occur | treeWAS 0001 | scores 2 and 3 of real and simulated loci with ambiguous nodes or missing genotypes; thresholds |
| 2 | `snp.sim` processes edges ordered by parent id, which is not root-to-tip after `midpoint()` (22 of 31 test trees): parent genotypes are copied before they exist | treeWAS 0002 | null distribution for every unrooted input tree |
| 3 | `snp.sim`: loci needing more substitutions than edges reset the result list inside the loop; repeated hits on one edge collapse; `sapply` returns a matrix when every edge gets the same number of loci (tiny trees) | treeWAS 0003 | null for user `n.subs` with entries above the number of edges; very small trees |
| 4 | NA pattern of simulated loci wrong (`sapply` matrix) when all loci have the same number k > 1 of NAs | treeWAS 0004 | null distribution in that situation |
| 5 | Categorical scores: `chisq.test` error on a monomorphic locus aborts the whole run; NaN null scores abort `quantile`/`density` | treeWAS 0005 | runs that fail upstream; no change otherwise |
| 6 | Categorical phenotypes: contingency columns pair the phenotype in input order with genotypes in tree order; pairwise step silently skipped for non-numeric locus names, or analyses other loci; needs a reconstruction (fails with the terminal test only); leaked row selection | treeWAS 0006 | `G0P*`/`G1P*` columns; pairwise results; terminal-only categorical runs |
| 7 | ML reconstruction ties broken at random (depends on the RNG state) | treeWAS 0007 | discrete ML runs at tied nodes |
| 8 | Numeric phenotypes with more than 2 values are replaced by the dense ranks of their distinct values (a misplaced assignment; the vignette presents ranking as an option) | treeWAS 0008 | continuous and discrete numeric phenotypes: scores 2 and 3, thresholds (about 25 % in the continuous test data set); `--phen-transform rank` gives ranks explicitly |
| 9 | `phangorn::fitch` on a polytomy resolves it at random (`multi2di`): the substitution count, hence `n.subs` and the null, is not reproducible and can be lower than the exact count | treeWAS 0011 | `n.subs`, null distribution for multifurcating trees |
| 10 | ACCTRAN on multifurcating trees pairs consecutive edge rows as siblings: states from the wrong children, i.e. a non-parsimonious reconstruction | phangorn 0003 | scores 2 and 3 on multifurcating trees |
| 11 | `ptree` drops to a vector when exactly one edge leads to an internal node (`Not a matrix`) | phangorn 0001 | trees with two internal nodes (runs that fail upstream) |

Details, reproducers and measured impact: [`validation/patches/README.md`](validation/patches/README.md). Items 10 and 11 are
bugs in phangorn (patched there); items 7 and 9 are handled inside treeWAS (the phangorn behaviour is a design choice, not
patched in the reference). As of 2026-12-03 none is fixed upstream (checked against the phangorn GitHub master).

### Deliberate differences in native mode

| aspect | R (and reference-r, upstream-r) | native | consequence |
|---|---|---|---|
| random generator | Mersenne Twister, one stream; `snp.sim` calls `set.seed` again before each stage, so stages reuse the same uniform stream | ChaCha8, independent streams keyed by (seed, stage, locus, attempt) | different (equally valid) null for the same seed; results do not depend on the number of threads; no chunking effects |
| p-values | `1 - ecdf(null)(score)`: fraction of null scores strictly greater; can be exactly 0 | `(1 + #{null >= score}) / (n_null + 1)` ([Phipson & Smyth 2010](https://doi.org/10.2202/1544-6115.1585)): never 0, conservative at ties; "equal" means equal within a relative tolerance of 1e-10 of the largest null score, and the same tolerance applies to `abs(score) > threshold` | p-values differ from R's; significance calls (by threshold) are unaffected except at exact ties |
| summation | R's `colSums` accumulates in x87 80-bit `long double` | correctly rounded double-double accumulation (plain `f64` where all terms are integers) | equal to R when R's sums are exact (binary phenotypes), else within 1 ulp |
| memory/chunking | `chunk.size`/`mem.lim` split the simulation | simulated loci are streamed one at a time; memory is O(threads x nodes + loci) | no chunking; R runs that used chunks cannot be reproduced |

### Step-up FDR corrections (`bh`, `by`)

`treewas-rs` adds two proper step-up false discovery rate procedures (`--p-value-correct bh` and `by`, treewas-rs
extensions not present in R treeWAS) applied per test to the per-locus p-values over the `m` non-`NaN` analysed loci
(rejecting loci with adjusted `q <= --p-value`, matching R's `p.adjust(..., "BH"|"BY") <= alpha` and `statsmodels`
`multipletests`). `bh` (Benjamini & Hochberg 1995) controls FDR under independence or positive regression dependence on
a subset (PRDS), which is the plausible regime for clonal microbial loci evaluated against a shared null distribution;
`by` (Benjamini & Yekutieli 2001) controls FDR under arbitrary dependence at the cost of dividing the threshold by the
harmonic factor `c(m) = sum_{i=1..m} 1/i ≈ ln(m) + 0.577`. In both modes `loci.tsv` and `significant.tsv` gain per-test
`q_value` columns and the reported score `threshold` is set so that `abs(score) > threshold` reproduces the exact
`{q <= level}` set.

**Monte Carlo floor caveat.** In `native` mode the smallest attainable p-value is `1 / (N + 1)` where `N` is the number
of simulated null loci (`--n-snps-sim`). Under `bh`/`by`, `K` loci sitting at the floor can only be rejected when
`K * level / (m * c) >= 1 / (N + 1)`, so fewer than `ceil(m * c / ((N + 1) * level))` floor-level hits cannot be called
significant regardless of effect size (with the default `N = 10 * m` and `level = 0.01`, BH needs at least 10
floor-level loci). Whenever `ceil(m * c / ((N + 1) * level)) > 1` under `bh`/`by`, `treewas` logs a warning (also
recorded in `summary.json`) and suggests increasing `--n-snps-sim`.

### Kept as in R although questionable

These are reproduced in all modes and documented, and are not patched in reference R; whether to change them is a
scientific decision for the user.

* **`--p-value-correct fdr`** is R treeWAS's literal `"fdr"` branch, not a standard FDR procedure: the threshold ends up
  at (about) the maximum of the null scores (the R source carries a comment questioning its own `p.adjust` call). On the
  example above, with `fdr` the thresholds are 0.5333, 3.0 and 0.7414, which equal the maximum absolute null scores of
  this run. It is kept under `fdr` for R parity; use `bh` or `by` for step-up FDR, or `bonf` (default) / `none`.
* **Bonferroni divides by the number of loci only**, not by loci x 3 tests (R's `n.tests` is always 1).
* **Missing genotypes are a third state in the reconstruction** (they take part as a state in the parsimony sets) but
  ambiguity in the Fitch substitution count. After the fix of item 1 a node whose set contains NA takes the weight of
  state 1 among the non-missing states; nodes with several equally parsimonious states stay fractional (0.5).

### Not ported

| R feature | status |
|---|---|
| tree building from SNPs (`tree.reconstruct`) | a tree must be supplied |
| plots (tree, Manhattan, null distribution) | none |
| ClonalFrameML reader (`readCFML`), `coalescent.sim`, `snp.sim` for associated loci, `phen.sim`, forward simulations | not ported; only the null simulation (`snp.sim` with no associated loci) is |
| `chunk.size`, `mem.lim` | not needed (streaming) |
| `"cor"` and `"fisher"` association tests | not ported (only terminal, simultaneous, subsequent) |
| `anc.ML` reconstruction of continuous *SNPs* | not ported (genotypes are 0/1/NA) |
| MPR fallback for the phenotype (reached in R only when ACCTRAN throws on a degenerate tree; with phangorn patch 0001 unreachable) | not ported |
| string ordering in R's locale collation | byte order is used; only the order of factor levels / combined locus names can differ when names mix case or punctuation |

## Validation

Correctness was established against R running in containers (R is not needed on the host).

**Fixtures.** `validation/gen_fixtures.R` runs the complete R pipeline, instrumented to dump every intermediate stage, on 14
data sets (`validation/datasets/`: the bundled example data of the R package, binary, missing data, unrooted and
multifurcating trees, continuous, categorical, discrete, many-substitution loci, tiny trees, and one data set per fixed bug)
and a number of variants (ML reconstruction, user `n.subs`, ...). It runs twice: in the upstream image
(`crates/treewas/tests/fixtures/pipeline/`) and in the reference image (`.../pipeline_reference/`); the instrumented run was
checked to give results `identical()` to a plain `treeWAS()` call. Tree reading and manipulation (`read.tree`,
`reorder`, `midpoint`, `drop.tip`) and the R random number streams have their own fixtures.

**What is compared how** (`cargo test`):

| quantity | comparison |
|---|---|
| tree processing, R random streams | identical |
| simulated loci in `reference-r` / `upstream-r` (root genomes, substitution counts, sampled edges, redraws, whole matrices) | identical (including the 100 x 92,300 example matrix) |
| Fitch counts, ACCTRAN and ML hard states, `n.subs` | identical |
| ML posteriors, continuous reconstruction (`fastAnc`) | within 1e-9, 1e-10 / 1e-12 |
| scores with the 80-bit sum emulation | bit-identical (except reconstruction-based scores of continuous phenotypes, within 1e-12 relative) |
| thresholds, p-values, significant sets, whole `treeWAS()` result, per mode against the matching fixture set | identical (binary phenotypes); see limitations for continuous |
| `native` downstream computations | scores, thresholds and significant sets equal to reference R's to floating-point tolerance, fed with the simulated loci of `reference-r`; p-values equal the Monte-Carlo p-values of those null scores |
| `native` null distributions | statistically (Kolmogorov-Smirnov) against reference R's; thread-count independence |

**Randomised differential test** (`validation/differential_test.sh`): random data sets (4-60 tips, 1-200 loci, binary,
unrooted, multifurcating, continuous, categorical and mixed phenotypes, zero-length edges, missing data, varied `n.snps.sim`) are run through both R images and the Rust CLI, seed 1 on both sides (for `upstream-r` on multifurcating trees the `n.subs` that R drew at random is passed to Rust); every score, p-value,
threshold, significant set and the whole null vector are compared. Result of the latest run (280 data sets, re-evaluated
with the current binary; identical = everything equal to a relative 1e-9):

| comparison | identical | only p-values differ (ties) | mismatch | both fail | R fails, Rust runs | Rust fails, R runs |
|---|---|---|---|---|---|---|
| `reference-r` vs reference R | 256 | 6 | 0 | 0 | 18 | 0 |
| `upstream-r` vs upstream R | 222 | 10 | 0 | 26 | 22 | 0 |

Per profile (reference-r): binary 35/0/0/0/5, binaryL 40/0/0/0/0, categorical 34/0/0/0/6, continuous 35/5/0/0/0,
mixed 35/1/0/0/4, multifurcating 37/0/0/0/3, unrooted 40/0/0/0/0 (identical / p-ties / mismatch / both fail / R fails).
In the `upstream-r` rows, "both fail" are inputs on which upstream R aborts because of the bugs above and the replay
reproduces the failure.

`native` cannot be bit-identical to R, so it is compared on significant sets and thresholds, with seed 1 on both sides:

| data sets (R ran) | all tests with identical significant sets | single tests identical | combined set identical | threshold ratio native/R (min / median / max) |
|---|---|---|---|---|
| 262 | 136 | 451 of 654 | 162 | 0.33 / 1.00 / 2.00 |

As the baseline, reference R at seed 1 compared with the port in `reference-r` mode at seed 2 gives 136 / 262, 444/654, 164
and 0.40 / 1.00 / 2.75: the disagreement of `native` with R is the same as the disagreement between two seeds of R
itself (many of these random data sets have only a handful of loci and ties in the null).

**Rebuild and rerun.** Everything is described in [`validation/README.md`](validation/README.md): building the images
(`podman build ...`; the upstream treeWAS sources come with the `vendor/treeWAS` submodule, so clone with `--recurse-submodules`), regenerating the fixtures, and running
the differential test (`validation/differential_test.sh 280`, needs podman, both images, python3 and the release binary).

### Known limitations

* **`reference-r` with continuous phenotypes**: `fastAnc` is ported as an equivalent O(n) algorithm, not bit for bit, so
  reconstruction-based scores differ from R's in the last digits. Where scores are tied this can move p-values (5 of 40
  continuous and 1 of 40 mixed data sets in the differential test; scores, thresholds and significant sets were equal).
* **Tied scores** in general: R decides which side of a tie a score falls on by last-bit noise; `native` uses a relative
  tolerance instead (see above).
* **R fails where the port runs** (no R reference exists): a single-locus matrix (`Unable to rearrange snps ...`),
  loci that are all duplicates (`argument is of length zero`), trees with 3 tips, categorical runs with exactly one
  significant locus (`'x' must be an array of at least two dimensions`), categorical runs with missing phenotypes.
* **Multifurcating trees**: `upstream-r` cannot reproduce R's random polytomy resolution; it needs a user-supplied `n.subs`
  to be compared with R. `reference-r` and `native` use the exact n-ary count.
* **String collation** is byte order, not the locale collation of R.
* The `reference-r` and `upstream-r` modes need `--seed` to fit in 32 bits.
* Loci that can never be polymorphic loop forever in R's simulation; here the run fails after 100,000 redraw rounds.
* Not compared with R: inputs larger than the fixtures (up to 100 individuals x 10,006 loci) and the differential test
  (up to 60 tips); the larger runs in [Performance](#performance) are not checked against R.

## Performance

Benchmark of upstream R `treeWAS()` (R 4.5.2, treeWAS 1.0 unmodified, container `treewas-ref`) against
`treewas run --mode native` (release build, thin LTO), on synthetic data. The scripts to reproduce it are in
[`validation/benchmark/`](validation/benchmark/README.md) (data and logs are not committed).

**Machine and conditions.** AMD Ryzen 7 7800X3D (8 cores / 16 threads, governor `powersave`), 30 GB RAM, Fedora 45, podman 6.2.1.
One session, one seed per dataset; other jobs ran on the machine intermittently (load average about 1-2 outside the runs).
Both tools were capped at 16 GB (R: `podman --memory=16g`; Rust: systemd scope `MemoryMax=16G`); a run that exceeds it is
killed (OOM). Time = whole-process wall time (GNU `time -v`; for R this includes about 2 s of start-up and package loading plus
reading the inputs); memory = peak resident set. R call: `treeWAS(snps, phen, tree, seed = 1, plots off)` with defaults (10 x loci
simulated, all three tests, parsimony, Bonferroni, p = 0.01); R is effectively single-threaded. Rust:
`--mode native --seed 1 --threads {1,16}`, same defaults. Repetitions: median of 3 where a run took < 60 s, else one run.
"R chunked" is R's own `chunk.size` mechanism with the best value of a coarse sweep (single runs): it still simulates 10 x loci in
total, but it **changes R's results** (see below), so it is a timing reference, not an equivalent computation.

| data (individuals x loci) | simulated loci | R default: time / memory | R chunked: time / memory | Rust 1 thread | Rust 16 threads | speed-up vs R default (1 / 16 thr) | speed-up vs R chunked (1 / 16 thr) |
|---|---|---|---|---|---|---|---|
| bundled example, 100 x 10,006 (9,230 analysed) | 92,300 | 8.0 s / 1.0 GB | 6.9 s / 747 MB (chunk 1000) | 0.21 s / 18 MB | 0.06 s / 18 MB | 38x / 134x | 33x / 114x |
| 100 x 10k | 100,000 | 7.2 s / 877 MB | 3.0 s / 459 MB (chunk 1000) | 0.19 s / 18 MB | 0.06 s / 20 MB | 38x / 120x | 16x / 50x |
| 200 x 50k | 500,000 | 55.8 s / 5.1 GB | 16.0 s / 1.4 GB (chunk 5000) | 1.67 s / 76 MB | 0.46 s / 91 MB | 33x / 121x | 10x / 35x |
| 500 x 100k | 1,000,000 | **OOM at 16 GB** | 61.5 s / 4.9 GB (chunk 10000) | 8.69 s / 212 MB | 2.18 s / 213 MB | - | 7x / 28x |
| 500 x 100k, 2 % NA | 1,000,000 | not run (OOMs at this size) | 92.2 s / 5.4 GB (chunk 10000) | 8.16 s / 214 MB | 2.23 s / 213 MB | - | 11x / 41x |
| 500 x 100k, continuous phenotype | 1,000,000 | not run | 62.6 s / 4.9 GB (chunk 10000) | 8.72 s / 213 MB | 2.29 s / 213 MB | - | 7x / 27x |
| 1000 x 100k | 1,000,000 | not run | 132.3 s / 9.1 GB (chunk 10000) | 15.84 s / 404 MB | 4.08 s / 404 MB | - | 8x / 32x |
| 2000 x 200k | 2,000,000 | **OOM at 16 GB** (3 settings tried) | - | 59.68 s / 1.5 GB | 15.57 s / 1.5 GB | - | - |
| 5000 x 500k | 5,000,000 | not attempted | - | 399.4 s / 9.4 GB | 102.8 s / 9.4 GB | - | - |

(`-`: not run or did not finish.) `--mode reference-r` (bit-reproducible with R's 80-bit sums) is 1.3-1.8x slower than `native`
at 16 threads (e.g. 27.7 s vs 15.6 s at 2000 x 200k).

Null planning uses an interval tip-sum check (plan stage on 59,353 tips x 50,000 simulated loci: 243 s -> 0.32 s, identical results).

**Findings.**

* **R's limit is memory.** The default call needs 5.1 GB at 200 x 50k and does not fit in 16 GB at 500 x 100k (killed after
  78 s at 16.4 GB; input reading alone had taken 20 s). With `chunk.size` R completes, but time and memory depend strongly and
  non-monotonically on it: at 500 x 100k, `mem.lim = 16` (R chose chunk size 5556) took 211 s and 15.1 GB, chunk size 10000
  took 39.7 s (`treeWAS()`) and 5.0 GB; at 1000 x 100k two chunk sizes were OOM-killed. 2000 x 200k could not be completed by R in
  any of three attempts (`read.table` + chunk 5000, `mem.lim = 16`, `data.table::fread` + chunk 5000). No R run hit the 30-minute
  timeout. The largest completed R run took 2.2 min (1000 x 100k, chunked).
* **Speed-up.** Where R ran unchunked, Rust is 33-38x faster on one thread and 120-134x on 16 threads (whole process). Against
  the best chunked R it is 7-33x (1 thread) and 27-114x (16 threads); the largest factors are at small sizes where R's fixed
  overhead dominates (absolute Rust times of 0.06-0.2 s there are partly process start-up). Rust native was never slower than R.
  Compute (without reading) scales 3.8-7.2x from 1 to 16 threads on this 8-core/SMT CPU.
* **Reading the input is the largest single stage for Rust at big sizes.** The gzip + TSV parse is single-threaded: 50 s of the
  103 s at 5000 x 500k (16 threads), 8 s of 15.6 s at 2000 x 200k, 1.0 s of 2.2 s at 500 x 100k. Hence end-to-end the 1 -> 16
  thread gain is only 3.2-4.0x.
* **Chunked R is not the same computation.** With `chunk.size`, R's null distribution and threshold are per chunk and the
  reported significant set is a union over chunks: e.g. at 500 x 100k with chunk 10000, 16 terminal hits vs 10 for Rust
  (and 10 for R with `mem.lim = 16`); simultaneous thresholds 3.495 vs 5. Rust, R with `mem.lim = 16` and the planted truth agree
  there (10 of 10 in every test).
* **Agreement where R ran unchunked** (example, 100 x 10k, 200 x 50k): thresholds within 0-10 %; every locus R calls significant
  is also called by Rust, which calls slightly more in `subsequent` (10 vs 9 at 100 x 10k, 8 vs 6 at 200 x 50k) through a slightly
  lower threshold; all 10 planted loci are recovered in the union by both tools. The runs use different RNGs (native mode), so
  they are not expected to be identical.
* For the continuous phenotype neither tool recovered any planted locus (the signal is weak against the Bonferroni threshold of 10^6
  null loci; Rust reports 0 significant loci, chunked R 2/1/1 other loci): that dataset validates timing only, not power.

**Limitations.** One machine, one session, one seed per dataset, and synthetic data (coalescent trees, a simple homoplasy model,
planted loci that copy the phenotype); real data have other substitution-count distributions, which change the cost of the
null simulation in both tools. The `chunk.size` sweep was coarse, single runs except where stated, so "R chunked" is the best
value tried, not an optimum. The CPU governor was `powersave`, and Rust 16-thread times at the smallest sizes are the least
stable (first-rep outliers 0.10 vs 0.06 s). R's input reading used base `read.table` (a faster reader would shorten R's whole-process
time, not `treeWAS()` time). Peak memory is the process's maximum RSS; for OOM-killed runs it is the value at the kill. Rust memory
was not profiled further. The runs are not checked against R beyond the comparison above; no extrapolation beyond the measured sizes is made.

## Repository layout

```
crates/treewas/        library crate `treewas`
  src/pipeline/        the driver (port of treeWAS(): cleaning, phenotype typing, simulation, scoring, pairwise tests)
  src/asr/             ancestral state reconstruction (Fitch counts, ACCTRAN, discrete ML, continuous)
  src/simulate.rs      null simulation (R-compatible plan and native plan)
  src/scores.rs        the three association scores        src/significance.rs  thresholds, p-values, result tables
  src/tree.rs, newick.rs, tree/midpoint.rs   ape-compatible phylogeny, reorder, drop.tip, midpoint, Newick
  src/rng.rs, native_rng.rs                  R's Mersenne Twister / sample(); the native ChaCha8 streams
  src/rstats.rs        R-compatible statistics (quantile, ecdf, chisq.test, 80-bit sums, ...)
  src/data.rs, io.rs   SnpMatrix, Phenotype, readers
  tests/               unit, fixture and API tests;  tests/fixtures/  golden files from R (about 12 MB + reference set)
crates/treewas-cli/    binary `treewas` (clap)
crates/treewas-py/     Python bindings (PyO3; maturin; pure-Python layer in python/treewas)
validation/            container files, R fixture generators, datasets, patches, differential test; README.md, FIXTURES.md
vendor/                git submodules: pristine upstream treeWAS, phangorn, ape, phytools, R at pinned versions
ref/, scratch/         untracked: papers/theses (PDF) and working files
```

## Development

```sh
cargo test --workspace --release              # unit, fixture, API and CLI tests (a few seconds to a minute)
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --check
cargo doc --workspace --no-deps               # warning-free
cd crates/treewas-py && uv run pytest         # Python tests (after `uv run maturin develop --release --uv`)
```

Two ignored tests are benchmarks (`cargo test --release -p treewas --test simulate_bench -- --ignored --nocapture`).
Fixtures and containers: [`validation/README.md`](validation/README.md), format and a list of R quirks:
[`validation/FIXTURES.md`](validation/FIXTURES.md).

## Licence and attribution

treewas-rs is free software under the **GNU General Public License, version 3 or (at your option) any later version**
(SPDX `GPL-3.0-or-later`); the full text is in [`LICENSE`](LICENSE). It is a modified, ported work derived from treeWAS
(Copyright (C) 2017 Caitlin Collins, with Xavier Didelot; GPL >= 2 upstream) and incorporates algorithms ported from
phangorn, ape, phytools and R itself; ported and modified in 2026 by the treewas-rs authors. [`NOTICE`](NOTICE) lists the
upstream works, copyright holders and licences. Not affiliated with or endorsed by the authors of treeWAS. The submodules in `vendor/` keep their own licences.
