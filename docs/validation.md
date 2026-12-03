# Validation

Correctness was established against R running in containers (R is not needed on the host).

## Fixtures

`validation/gen_fixtures.R` runs the complete R pipeline, instrumented to dump every intermediate
stage, on 16 datasets (`validation/datasets/`: the bundled example data of the R package, binary,
missing data, unrooted and multifurcating trees, continuous, categorical, discrete,
many-substitution loci, tiny trees, a single locus, and one dataset per fixed bug) and a number of
variants (ML reconstruction, user `n.subs`, ...).

It runs twice: in the upstream image (`crates/treewas/tests/fixtures/pipeline/`) and in the
reference image (`crates/treewas/tests/fixtures/pipeline_reference/`); the instrumented run was
checked to give results `identical()` to a plain `treeWAS()` call. Tree reading and manipulation
(`read.tree`, `reorder`, `midpoint`, `drop.tip`) and the R random number streams have their own
fixtures.

## What is compared (`cargo test`)

| Quantity | Comparison |
|---|---|
| Tree processing, R random streams | identical |
| Simulated loci in `reference-r` / `upstream-r` (root genomes, substitution counts, sampled edges, redraws, whole matrices) | identical (including the 100 x 92,300 example matrix) |
| Fitch counts, ACCTRAN and ML hard states, `n.subs` | identical |
| ML posteriors; continuous reconstruction (`fastAnc`) | within 1e-9 (posteriors); within 1e-10 (`fastAnc` values) |
| Scores with the 80-bit sum emulation | bit-identical (except reconstruction-based scores of continuous phenotypes, within 1e-12 relative) |
| Thresholds, p-values, significant sets, whole `treeWAS()` result, per mode against the matching fixture set | identical (binary phenotypes); see [Known limitations](#known-limitations) for continuous |
| `native` downstream computations | scores, thresholds and significant sets equal to reference R's to floating-point tolerance, fed with the simulated loci of `reference-r`; p-values equal the Monte-Carlo p-values of those null scores |
| `native` null distributions | statistically (Kolmogorov-Smirnov) against reference R's; thread-count independence |

## Randomised differential test

`validation/differential_test.sh` generates random datasets (4–60 tips, 1–200 loci, binary,
unrooted, multifurcating, continuous, categorical and mixed phenotypes, zero-length edges, missing
data, varied `n.snps.sim`) and runs them through both R images and the Rust CLI with seed 1 on both
sides (for `upstream-r` on multifurcating trees, the `n.subs` that R drew at random is passed to
Rust). Every score, p-value, threshold, significant set and the entire null vector are compared.

Result of the latest run of all 280 datasets ("identical" means everything equal within relative
`1e-9`):

| Comparison | Identical | Only p-values differ (ties) | Mismatch | Both fail | R fails, Rust runs | Rust fails, R runs |
|---|---|---|---|---|---|---|
| `reference-r` vs reference R | 274 | 6 | 0 | 0 | 0 | 0 |
| `upstream-r` vs upstream R | 222 | 10 | 0 | 44 | 4 | 0 |

Per profile, 40 datasets each (`reference-r`: identical / p-ties; `upstream-r`: identical / p-ties /
both fail / R fails):

| Profile | `reference-r` | `upstream-r` |
|---|---|---|
| `binary` | 40 / 0 | 33 / 0 / 6 / 1 |
| `binaryL` | 40 / 0 | 37 / 0 / 3 / 0 |
| `categorical` | 40 / 0 | 31 / 0 / 7 / 2 |
| `continuous` | 35 / 5 | 26 / 9 / 5 / 0 |
| `mixed` | 39 / 1 | 25 / 1 / 13 / 1 |
| `multifurcating` | 40 / 0 | 31 / 0 / 9 / 0 |
| `unrooted` | 40 / 0 | 39 / 0 / 1 / 0 |

In the `upstream-r` row, "both fail" are inputs on which upstream R aborts because of the bugs
listed under [Differences from R treeWAS](differences.md) and the replay reproduces the failure.
The four "R fails, Rust runs" cases are other upstream failures that `upstream-r` does not replay
(`argument is of length zero`, `n < m` twice, `all arguments must have the same length`).

This 280-dataset run predates the last reorganisation of the patches (the fixes for polytomies in
the Fitch count and for ties in ML reconstruction moved from phangorn into treeWAS, with identical
fixtures). After that change a 105-dataset run gave, for `reference-r`, 104 identical, 1 with
p-value ties only, and no mismatch or failure.

`native` cannot be bit-identical to R because it uses a different random number generator, so it is
compared on significant sets and thresholds, with seed 1 on both sides:

| Datasets | All tests with identical significant sets | Single tests identical | Combined set identical | Threshold ratio `native`/R (min / median / max) |
|---|---|---|---|---|
| 280 | 151 | 499 of 706 | 177 | 0.33 / 1.00 / 3.00 |

As a baseline, comparing reference R at seed 1 with the port in `reference-r` mode at seed 2 gives
150 / 280, 491 of 706, 178, and 0.40 / 1.00 / 4.91: the disagreement of `native` with R matches the
disagreement between two seeds of R itself. Many of these random datasets have only a handful of
loci and ties in the null; see also the note on seed dependence under [Method](method.md).

## Rebuilding and rerunning

Full instructions for building the containers (`podman build ...`; requires the `vendor/`
submodules), regenerating the fixtures and running `validation/differential_test.sh 280` are in
[`validation/README.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/README.md).
Fixture format and R quirks are documented in
[`validation/FIXTURES.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/FIXTURES.md).

## Known limitations

- **`reference-r` with continuous phenotypes:** `fastAnc` is ported as an equivalent O(n)
  algorithm, not bit for bit, so reconstruction-based scores differ from R's in the last digits.
  Where scores are tied this can move p-values (5 of 40 continuous and 1 of 40 mixed datasets in
  the differential test; scores, thresholds and significant sets were equal).
- **Tied scores in general:** R decides which side of a tie a score falls on by last-bit noise;
  `native` uses a relative tolerance instead (see
  [Deliberate differences in native mode](differences.md#deliberate-differences-in-native-mode)).
- **Upstream R fails where the port runs:** on inputs such as a single-locus matrix, a categorical
  run with exactly one significant locus, or a tree with 3 tips, upstream R aborts. Reference R
  (with the patches listed under [Differences from R treeWAS](differences.md)) and the port run them; `upstream-r` reproduces the failures it knows
  about, and 4 of 280 random inputs failed in upstream R for other reasons (see above).
- **Multifurcating trees:** `upstream-r` cannot reproduce R's random polytomy resolution; it needs a
  user-supplied `n.subs` to be compared with R. `reference-r` and `native` use the exact n-ary
  count.
- **String collation** is byte order, not the locale collation of R.
- The `reference-r` and `upstream-r` modes require `--seed` to fit in 32 bits.
- Loci that can never be polymorphic loop forever in R's simulation; here the run fails after
  100,000 redraw rounds.
- **Not compared with R:** inputs larger than the fixtures (up to 100 individuals x 10,006 loci)
  and the differential test (up to 60 tips); the larger runs in [Performance](performance.md) are
  not checked against R.
