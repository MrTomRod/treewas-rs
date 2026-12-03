# Differences from R treeWAS

## Upstream bugs fixed

Fixed in `native` and `reference-r` modes; `upstream-r` replays them. Patch files are in
[`validation/patches/treeWAS/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/patches/treeWAS)
and
[`validation/patches/phangorn/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/patches/phangorn).
"Can change" lists the results that differ from upstream R.

| # | Symptom in upstream R | Patch | Can change |
|---|---|---|---|
| 1 | Ambiguous ancestral states: `as.logical()` turns every fraction into 1 for simulated (logical) loci but not for real (numeric) ones; `{1,NA}` gives 1/2 but `{0,NA}` gives 0, `{0,1,NA}` gives 1/3; ML branch with logical input depends on which states occur | treeWAS 0001 | scores 2 and 3 of real and simulated loci with ambiguous nodes or missing genotypes; thresholds |
| 2 | `snp.sim` processes edges ordered by parent id, which is not root-to-tip after `midpoint()` (22 of 31 test trees): parent genotypes are copied before they exist | treeWAS 0002 | null distribution for every unrooted input tree |
| 3 | `snp.sim`: loci needing more substitutions than edges reset the result list inside the loop; repeated hits on one edge collapse; `sapply` returns a matrix when every edge gets the same number of loci (tiny trees) | treeWAS 0003 | null for user `n.subs` with entries above the number of edges; very small trees |
| 4 | NA pattern of simulated loci wrong (`sapply` matrix) when all loci have the same number k > 1 of NAs | treeWAS 0004 | null distribution in that situation |
| 5 | Categorical scores: `chisq.test` error on a monomorphic locus aborts the whole run; NaN null scores abort `quantile`/`density` | treeWAS 0005 | runs that fail upstream; no change otherwise |
| 6 | Categorical phenotypes: contingency columns pair the phenotype in input order with genotypes in tree order; pairwise step silently skipped for non-numeric locus names, or analyses other loci; needs a reconstruction (fails with the terminal test only); leaked row selection | treeWAS 0006 | `G0P*`/`G1P*` columns; pairwise results; terminal-only categorical runs |
| 7 | ML reconstruction ties broken at random (depends on the RNG state) | treeWAS 0007 | discrete ML runs at tied nodes |
| 8 | Numeric phenotypes with more than 2 values are replaced by the dense ranks of their distinct values (a misplaced assignment; the vignette presents ranking as an option) | treeWAS 0008 | continuous and discrete numeric phenotypes: scores 2 and 3, thresholds (about 25% in the continuous test data set); `--phen-transform rank` gives ranks explicitly |
| 9 | `phangorn::fitch` on a polytomy resolves it at random (`multi2di`): the substitution count, hence `n.subs` and the null, is not reproducible and can be lower than the exact count | treeWAS 0011 | `n.subs`, null distribution for multifurcating trees |
| 10 | ACCTRAN on multifurcating trees pairs consecutive edge rows as siblings: states from the wrong children, i.e. a non-parsimonious reconstruction | phangorn 0003 | scores 2 and 3 on multifurcating trees |
| 11 | `ptree` drops to a vector when exactly one edge leads to an internal node (`Not a matrix`) | phangorn 0001 | trees with two internal nodes (runs that fail upstream) |
| 12 | `simultaneous.test` / `subsequent.test` drop a one-column matrix to a vector, so the categorical pairwise step fails when exactly one locus is significant | treeWAS 0009 | runs that fail upstream |
| 13 | A `snps` matrix with a single locus fails (row and column subsets drop to vectors) | treeWAS 0010 | runs that fail upstream |

Details, reproducers and measured impact are in
[`validation/patches/README.md`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/patches/README.md).
Items 10 and 11 are bugs in phangorn (patched there); items 7 and 9 are handled inside treeWAS
(the phangorn behaviour is a design choice, not patched in the reference). As of 2026-12-03 none
is fixed upstream (checked against the phangorn GitHub master). The two phangorn fixes were
submitted as [KlausVigo/phangorn#191](https://github.com/KlausVigo/phangorn/pull/191), open at
that date.

## Deliberate differences in native mode

| Aspect | R (and `reference-r`, `upstream-r`) | `native` | Consequence |
|---|---|---|---|
| Random generator | Mersenne Twister, one stream; `snp.sim` calls `set.seed` again before each stage, so stages reuse the same uniform stream | ChaCha8, independent streams keyed by `(seed, stage, locus, attempt)` | Different (equally valid) null for the same seed; results do not depend on the number of threads; no chunking effects |
| P-values | `1 - ecdf(null)(score)`: fraction of null scores strictly greater; can be exactly `0` | `(1 + #{null >= score}) / (n_null + 1)` ([Phipson & Smyth 2010](https://doi.org/10.2202/1544-6115.1585)): never `0`, conservative at ties; "equal" means equal within a relative tolerance of `1e-10` of the largest null score, and the same tolerance applies to `abs(score) > threshold` | P-values differ from R's; significance calls (by threshold) are unaffected except at exact ties |
| Summation | R's `colSums` accumulates in x87 80-bit `long double` | Correctly rounded double-double accumulation (plain `f64` where all terms are integers) | Equal to R when R's sums are exact (binary phenotypes), else within 1 ulp |
| Memory / chunking | `chunk.size` / `mem.lim` split the simulation | Simulated loci are streamed one at a time; memory is `O(threads x nodes + loci)` | No chunking; R runs that used chunks cannot be reproduced |

## Extensions beyond R treeWAS

### Step-up FDR corrections (`bh`, `by`)

`treewas-rs` adds two step-up false discovery rate procedures (`--p-value-correct bh` and `by`,
not present in R `treeWAS()`), applied per test to the per-locus p-values over `m = n_valid * n_tests`
hypotheses (`n_valid` is the number of non-`NaN` analysed loci; `n_tests` defaults to `1` per test,
as in R). Loci are rejected when their adjusted q-value satisfies `q <= --p-value`, matching R's
`p.adjust(..., "BH" | "BY") <= alpha` and `statsmodels` `multipletests`.

- **`bh` (Benjamini & Hochberg 1995):** controls FDR under independence or positive regression
  dependence on a subset (PRDS), which is the plausible regime for clonal microbial loci evaluated
  against a shared null distribution.
- **`by` (Benjamini & Yekutieli 2001):** controls FDR under arbitrary dependence at the cost of
  dividing the rejection threshold by the harmonic factor `c(m) = sum_{i=1..m} 1/i ≈ ln(m) + 0.577`.

In both modes, `loci.tsv`, `significant.tsv` and any categorical `pairwise.*.tsv` tables gain
per-test `q_value` columns (and Python results expose `q_values` / `q_value` attributes). Because
`p_vals` is monotone non-increasing in `|score|` and `q_vals` is monotone non-decreasing in
`p_vals`, the reported score `threshold` is set to the largest non-rejected finite `|score|` (or
`0.0` / `-1.0` if all loci are rejected, or `max(|corr_dat|, max(|corr_sim|))` if none is rejected)
so that `abs(score) > threshold` reproduces the exact `{q <= level}` set with a finite threshold.
`--p-value-by density` is ignored for `bh` and `by` (with a notice), because significance is
determined directly from the per-locus p-values.

!!! warning "Monte Carlo floor caveat"
    In `native` mode, the smallest attainable p-value is `1 / (N + 1)`, where `N` is the number of
    simulated null loci (`--n-snps-sim`). Under `bh` / `by`, `K` loci sitting at the floor can only
    be rejected when `K * level / (m * c) >= 1 / (N + 1)`, so fewer than
    `ceil(m * c / ((N + 1) * level))` floor-level hits cannot be called significant regardless of
    effect size (with the default `N = 10 * m` and `level = 0.01`, BH needs at least 10 floor-level
    loci). Whenever `ceil(m * c / ((N + 1) * level)) > 1` under `bh` / `by` in `native` mode,
    `treewas` logs a warning (also recorded in `summary.json`) and suggests increasing
    `--n-snps-sim`.

In `reference-r` and `upstream-r` modes, `bh` and `by` are accepted as `treewas-rs` extensions
applied to the R-mode (`1 - ecdf`) p-values, with a notice in the log and `summary.json`.

### Configurable null polymorphism threshold

R's `treeWAS()` hardcodes `polyThres = 0.01` inside `snp.sim()`, discarding any simulated locus
whose minor allele occurs in fewer than `max(1, n_tips * 0.01)` individuals. `treewas-rs` exposes
this cutoff as `--poly-threshold` (`poly_threshold` in Python, `SimOptions::poly_threshold` in
Rust), accepting values in `[0, 0.5)` with default `0.01`. Setting `--poly-threshold 0` disables
the frequency cutoff while still requiring every simulated locus to be polymorphic (at least one
copy of each allele).

When one or more analysed polymorphic real loci have minor-allele count below
`ceil(n_tips * poly_threshold)`, `treewas-rs` logs a warning (also recorded in `summary.json`)
that the null simulation may not match rare variants. In `reference-r` and `upstream-r` modes, a
non-default `--poly-threshold` is allowed as a `treewas-rs` extension and emits a notice.

## Kept as in R although questionable

These are reproduced in all modes and documented, and are not patched in reference R; whether to
change them is a scientific decision for the user.

- **`--p-value-correct fdr`** is R treeWAS's literal `"fdr"` branch, not a standard FDR procedure:
  the threshold ends up at (about) the maximum of the null scores (the R source carries a comment
  questioning its own `p.adjust` call). On the [Quick start](quickstart.md) example, with `fdr`
  the thresholds are 0.5333, 3.0 and 0.7414, which equal the maximum absolute null scores of that
  run. It is kept under `fdr` for R parity; use `bh` or `by` for step-up FDR, or `bonf` (default)
  / `none`.
- **Bonferroni divides by the number of loci only**, not by `loci x 3 tests` (R's `n.tests` is
  always 1).
- **Missing genotypes are a third state in the reconstruction** (they take part as a state in the
  parsimony sets) but ambiguity in the Fitch substitution count. After the fix of item 1 above, a
  node whose set contains `NA` takes the weight of state `1` among the non-missing states; nodes
  with several equally parsimonious states stay fractional (`0.5`).
- **Pairwise post-hoc q-values are not adjusted across level pairs.** For a categorical phenotype,
  each `pairwise.*.tsv` table analyses one pair of levels and applies the chosen correction
  (Bonferroni, `bh`, `by`, ...) only over the loci that were significant in the omnibus test
  (`m` = number of omnibus-significant loci), separately for each pair and test. Nothing is
  adjusted across the `K * (K - 1) / 2` pairs, and with a single omnibus-significant locus
  (`m = 1`) the `q_value` equals the `p_value`. The `q_value` columns therefore do not control the
  FDR over all pairs; adjust across pairs yourself if you need that.

## Not ported

| R feature | Status |
|---|---|
| Tree building from SNPs (`tree.reconstruct`) | A tree must be supplied |
| Plots (tree, Manhattan, null distribution) | None |
| ClonalFrameML reader (`readCFML`), `coalescent.sim`, `snp.sim` for associated loci, `phen.sim`, forward simulations | Not ported; only the null simulation (`snp.sim` with no associated loci) is |
| `chunk.size`, `mem.lim` | Not needed (streaming) |
| `"cor"` and `"fisher"` association tests | Not ported (only `terminal`, `simultaneous`, `subsequent`) |
| `anc.ML` reconstruction of continuous *SNPs* | Not ported (genotypes are `0`/`1`/`NA`) |
| MPR fallback for the phenotype (reached in R only when ACCTRAN throws on a degenerate tree; with phangorn patch 0001 unreachable) | Not ported |
| String ordering in R's locale collation | Byte order is used; only the order of factor levels / combined locus names can differ when names mix case or punctuation |
