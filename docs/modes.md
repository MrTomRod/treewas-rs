# Modes

!!! warning "Planned removal of R modes in 2.0.0"
    The `reference-r` and `upstream-r` modes are planned to be dropped in version 2.0.0, leaving
    only the `native` implementation. The 1.x releases (latest: `v1.1.1`) remain available for
    R-reproducible runs. See [Versions & roadmap](v1.0.0.md) for details.

The computation is one pipeline in which a few components can be swapped. The option `--mode`
(`mode=` in Python, `TreeWasOptions::mode` in Rust) chooses the set:

| Mode | Guarantee | Use it for |
|---|---|---|
| `native` (default) | Same statistical method as reference R, implemented the natural Rust way. Not bit-comparable with R. | Analyses. Fast, results independent of the number of threads, fixed bugs, Monte-Carlo p-values. |
| `reference-r` | For the same inputs and `--seed` (a 32-bit integer) it reproduces **reference R** bit for bit: simulated loci, scores, thresholds, p-values, significant sets (continuous phenotypes: see [Known limitations](validation.md#known-limitations)). | Checking the port against R; getting R's exact numbers from a corrected R. |
| `upstream-r` | Additionally replays the known bugs of the unpatched package, so it reproduces **upstream R** wherever upstream R runs. | Comparing with published results obtained with the unpatched package. |

## Terms

- **upstream R**: the published `treeWAS` 1.0 (commit `f44fe94`) with `phangorn` 2.12.1, `ape`
  5.8-1, `phytools` 2.5-2, R 4.5.2, unmodified (container image `treewas-ref`).
- **reference R**: the same with the patches in
  [`validation/patches/`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/patches/README.md)
  applied to treeWAS and phangorn (container image `treewas-reference`). Every bug the port fixes
  has a patch, so that the fixed behaviour is validated against R and not only against itself.

## Components by mode

From `treewas::pipeline::Mode`:

| Component | `native` | `reference-r` | `upstream-r` |
|---|---|---|---|
| Random draws | ChaCha8, independent stream per locus and stage, any `u64` seed, independent of the thread count | R's Mersenne Twister with R's draw order and reseeding points (`i32` seed) | as `reference-r` |
| Null simulation | `NullSimulation::plan_native` (per-locus streams; parallel) | `NullSimulation::plan` (R's sequential stream) | `plan`, with R's invalid edge order |
| Score sums | double-double accumulator (correctly rounded) | R's 80-bit `colSums` emulated | as `reference-r` |
| P-values | Monte-Carlo `(1 + #{null >= score}) / (n_null + 1)` with tie tolerance | `1 - ecdf` (R's) | as `reference-r` |
| Numeric phenotype with > 2 values | as given | as given | replaced by dense ranks (R bug) |
| Ambiguous ACCTRAN states | one rule for real and simulated loci | same | numeric for real, logical for simulated loci; asymmetric NA rule |
| Polytomies (Fitch count, ACCTRAN) | exact n-ary rule | exact n-ary rule | R's: random resolution, edge-pair traversal |
| NA mask when all loci have the same number of NAs | intended pattern | intended pattern | R's scrambled pattern |
| Categorical: constant locus / NaN null scores | score 0 / dropped | score 0 / dropped | error |
| Categorical pairwise step | aligned, loci by position | same | R's bugs |
| Continuous reconstruction (`fastAnc`) | same O(n) algorithm in all modes: equal to R to about 1e-12, not bit-identical | same | same |
| Ties in discrete ML reconstruction | first maximum in all modes (upstream's random tie breaking is not replayed) | same | same |

`native` and the R modes share all downstream code (reconstruction, scores, thresholds). Fed with
the same simulated loci, `native` reproduces reference R exactly (apart from the p-value definition
and summation); only the random draws of the null differ, so its thresholds fluctuate around R's by
the usual Monte-Carlo error (see [Validation](validation.md)).
