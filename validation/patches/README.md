# Patches to the reference R packages

**Reference R** = treeWAS + phangorn with these patches; **upstream R** = unpatched.  The Rust default (`Mode::Native`) and
`Mode::ReferenceR` implement the patched behaviour, `Mode::UpstreamR` replays the unpatched one.  Every bug the Rust port fixes
has a patch, so the default is validated against R and not only against itself.

* `treeWAS/` -- against the `vendor/treeWAS` submodule (upstream commit `f44fe94`); also the commits of branch `reference-fixes` in the maintainer's local clone
  (`git format-patch master..reference-fixes`).  `vendor/treeWAS` itself stays at the pinned upstream commit.
* `phangorn/` -- against the phangorn 2.12.1 CRAN source (the `vendor/phangorn` submodule); `Containerfile.reference` applies the series to a copy of it.
  Only the two genuine phangorn bugs are patched (0001, 0003).  `phangorn/not-used-by-reference/` holds 0002 (`fitch`) and 0004
  (`phangorn.ties` option): improvements that treeWAS now does itself (treeWAS 0011 and 0007); kept for the phangorn branch, not applied.
* The same fixes are published as branches of the maintainer's forks, pending upstream:
  https://github.com/MrTomRod/treeWAS/tree/reference-fixes (11 commits on upstream `f44fe94`; branch `reference-fixes-v2` until the owner publishes it) and
  https://github.com/MrTomRod/phangorn/tree/reference-fixes (4 commits on upstream tag `v2.12.1`, of which the reference uses 0001 and 0003).
  The patch files in this directory remain the canonical copy used to build the reference image.
* The image `treewas-reference` (`validation/Containerfile.reference`) applies both series; `/opt/reference-patches.txt` lists
  names and sha256.  Regenerate fixtures: see `validation/README.md`.

Not patched on purpose (judgement calls, identical in reference and upstream R): the `fdr` procedure, the Bonferroni divisor
(`n.tests` is always 1), R's p-value definition `1 - ecdf` (Native reports Monte-Carlo p-values instead).

## treeWAS

| # | file | what |
|---|---|---|
| 0001 | `reconstruct.R` | consistent ambiguous ACCTRAN states (real = simulated loci; symmetric NA rule); ML logical branch |
| 0002 | `snp.sim.R` | valid root-to-tips edge order |
| 0003 | `snp.sim.R` | per-site sampling, repeated hits flip repeatedly, no `sapply` shape changes |
| 0004 | `treeWAS.R` | NA pattern of the simulated snps when all loci have the same number of NAs |
| 0005 | `terminal.test.R`, `subsequent.test.R`, `get.sig.snps.R`, `utils.R` | categorical scores: constant locus scores 0; NaN null scores ignored |
| 0006 | `treeWAS.R` | categorical phenotypes: aligned contingency tables, pairwise step by locus position, no reconstruction needed for terminal-only runs |
| 0007 | `reconstruct.R` | deterministic tie breaking in discrete ML (own helper `.ml.hard.states`, no phangorn patch needed) |
| 0008 | `treeWAS.R` | numeric phenotypes are not replaced by their ranks |
| 0009 | `simultaneous.test.R`, `subsequent.test.R` | single significant locus: keep the matrix a matrix (`drop = FALSE`) |
| 0010 | `treeWAS.R`, `reconstruct.R` | single-locus snps matrices (`drop = FALSE`) |
| 0011 | `fitch.R` | `get.fitch.n.mts`: exact, deterministic parsimony score on multifurcating trees (`phangorn::sankoff`) |

### 0001 consistent ambiguous states (`get.ancestral.pars`)

*Symptom.* (1) The real SNP matrix is numeric, the simulated one logical; for logical input the code applies `as.logical()`
to the reconstruction, so an ambiguous node is 0.5 for a real and 1 for a simulated locus (the null of the simultaneous and
subsequent scores is computed with another reconstruction than the data's).  (2) NA is a third state and the node value was
the raw "state 1" column: `{1,NA}` → 1/2 but `{0,NA}` → 0, `{0,1,NA}` → 1/3.  (3) `asr(type = "ML")`, logical branch:
`as.numeric(as.factor(.)) - 1` depends on which states occur (a matrix in which state 1 is the only reconstructed state became
all `FALSE`).

*Reproducer* (`0001-reproducer.R`; tree `((a,b),(c,d))`, value at the root, matrix with NA so that NA is a state):

| tips | numeric before | logical before | numeric after | logical after |
|---|---|---|---|---|
| 0,0,1,1   | 0.5 | TRUE | 0.5 | 0.5 |
| 1,1,NA,NA | 0.5 | TRUE | 1   | 1   |
| 0,0,NA,NA | 0   | FALSE| 0   | 0   |
| 0,1,NA,NA | 1/3 | TRUE | 0.5 | 0.5 |

*Fix.* Node value = weight of state 1 among the non-missing states of the normalised ACCTRAN set, `p1/(p0+p1)`; `{NA}` stays
NA; observed tips unchanged; the logical conversion only if the reconstruction is hard (0/1/NA).  Phenotype branch (no NA, no
logical conversion) and the ML branches (hard states) are unaffected.  Impact: `example`: 189 of 9230 real loci change in the
simultaneous score (max 1.0), 209 in the subsequent score (max 0.04); no significant set changes.

### 0002 snp.sim edge order

*Symptom.* `snp.sim` processes the edges ordered by parent node id, which is a root-to-tips order only if parent ids are smaller
than child ids.  After `phangorn::midpoint()` that fails often (22 of 31 test trees): the genotype of a parent that has not
been computed yet (the root genotype) is copied.  Dataset `midpoint_order`; impact there: terminal null 438/2400 loci differ.
*Fix.* An order in which every edge follows the edge into its parent (`.edge.order.topdown`); identical to the old order when
that was valid.

### 0003 snp.sim: per-site sampling, repeats, `sapply` shapes

*Symptom.* (a) With `max(n.mts) > l.edge` the branch resets `snps.loci <- list()` inside the loop: only the last locus survives
and everything else ends in the redraw loop; in the redraw loop one such locus makes *all* redrawn loci sampled with
replacement; the logical edge × locus matrix collapses repeated hits, so the "repeaters" code never runs.  (b) The per-edge
lists of loci are built with `sapply()`, which simplifies to a matrix when every edge is hit by the same number of loci (tiny
trees, a single redrawn locus): the loop then indexes the flattened matrix (datasets `tiny4`; upstream fails on `tiny3`).
*Fix.* Every locus is sampled on its own (`sample(prob = edge.length)`, with replacement only if `n.mts[e] > l.edge`), in the
same random-number order as before wherever the old code was valid; the loci hit on each edge are an explicit list (`split`);
an edge hit `h` times flips the state `h` times.  Dataset `many_subs/forced_nsubs`: now bit-comparable with the Rust plan.

### 0004 NA pattern of the simulated snps

*Symptom.* `NA.tab <- sapply(1:ncol(snps), function(e) which(is.na(snps[,e])))` returns a matrix when every locus has the same
number k > 1 of NAs; the flat indexing then copies a wrong pattern (2 NAs per locus → 1 NA per simulated locus).  Dataset
`same_na`: upstream finds 0 significant terminal loci, reference 3.  *Fix.* `lapply`.

### 0005 categorical scores

*Symptom.* `chisq.test()` stops with "'x' and 'y' must have at least 2 levels" for a monomorphic locus (real or simulated after NA
masking), which aborts the whole run (dataset `monomorphic_cat`); NaN null scores (e.g. `correct.prop = TRUE`) make `quantile()`
/ `density()` stop.  *Fix.* A locus without association scores 0 (`.chisq.stat`); NaN null scores are left out of the null
distribution.

### 0006 categorical phenotypes (contingency tables, pairwise step)

*Symptom.* (a) The `G0P<level>`/`G1P<level>` columns use `phen.input`, the phenotype in *input* order, with genotypes in tree
order (and including removed individuals): wrong counts whenever the orders differ; a genotype that does not occur at a locus
makes the table ragged.  (b) The pairwise step uses `sort(as.numeric(<locus names>))` as column indices: silently skipped for
non-numeric names, wrong loci for numbers that differ from the position; `pw.sig` matches names against indices.  (c) It needs
`phen.rec` (`combn(unique(phen.rec))`) and fails with only the terminal test (variant `categorical/terminal_only`).  (d) After the
simultaneous test `r.toKeep` is replaced by all rows for the following tests and the contingency table, and reconstruction rows
are subsetted by pair for tests whose edges refer to all nodes.  *Fix.* Phenotype labels aligned with the rows of `snps`; always
2k columns; loci found by name; pairs from the tips' phenotype; terminal test on the pair's individuals, the other tests on all
nodes, counts over the pair's individuals.

### 0007 / 0008

0007: `asr()` takes the discrete ML hard states from `ancestral.pml(return = "prob")` itself (`.ml.hard.states`: first maximum, with
`max.col`'s tolerance of 1e-5 of the row maximum) instead of `return = "phyDat"`, whose `max.col` breaks ties at random and consumes
the RNG; the hard states no longer depend on the RNG state.  0008: for a phenotype with more than two levels the driver converted a numeric phenotype with `as.numeric(as.character())`
and then, because the next line is outside the `else`, overwrote it with `as.numeric(as.factor())` = the dense ranks of the
distinct values: a continuous phenotype was reconstructed and tested as ranks.  The vignette presents rank transformation as a
user choice (`phen.cont.rank`).  Impact (datasets `continuous`, `discrete_numeric`): continuous thresholds change by ~25 %
(terminal 0.477 → 0.604, simultaneous 0.905 → 1.018), the significant sets do not change; `discrete_numeric` is unchanged (its
levels are 1..5).  `phen_transform = rank` reproduces the old behaviour on ranked input (`continuous/ranked_input`).

### 0009 single significant locus

*Symptom.* With a categorical phenotype and exactly one significant locus the pairwise step stops with `'x' must be an array of
at least two dimensions` (`colSums(sp.diffs)`): `snps.rec[edges[,1], ]` in `simultaneous.test` / `subsequent.test` drops to a vector
for a one-column matrix.  Upstream hit it with numeric locus names; with non-numeric names upstream skipped the step silently, so
patch 0006 (which runs the step) exposed it.  Reproducer `0009-reproducer.R` (before: `Error` for both name kinds; after: ok, six
pairs).  *Fix.* `drop = FALSE` in the three subsets.  The other subsets of the pairwise and result-table blocks
(`snps[rows, snps.sig, drop=FALSE]`, `snps.sim[...]`, reconstructions, `snps.tk`) already keep their dimensions.

### 0010 single-locus snps matrix

*Symptom.* `treeWAS()` fails for a snps matrix with one locus (`Unable to rearrange snps such that rownames(snps) match ...`, then
`length of 'dimnames' [1] not equal to array extent`): row/column subsets (`snps[ord, ]`, `snps[-which(..), ]`, `snps.rec[, index]`,
`t(snps.rec[, seq(2, ...)])` in `get.ancestral.pars`, the chunk subsets) drop to a vector.  `drop = FALSE` on those one-line
subsets (parsimony and ML checked, `0010-reproducer.R`; 12 of the 18 reference-R failures of the 280-dataset differential run).

## phangorn 2.12.1

Upstream status checked 2026-12-03: CRAN 2.12.1 is current; GitHub master (3.0.0 development) still has
`tmp <- tmp[tmp[,2]>Ntip(tree),]` in `ptree` (`R/ancestral.R:337`), `multi2di` in `fitch` (`R/fitch64.R:40`) and `max.col(x)` in
`highest_state`; no open issue found for the polytomy/RNG items.  Related closed issues: #112 (`ptree` expects a matrix, fixed in
c7581d5 for another case), #102 (ACCTRAN needs binary trees).

| # | what | upstream |
|---|---|---|
| 0001 | `ptree`: `drop = FALSE` | not fixed (`acctran2` already has it) |
| 0002 | `fitch`: deterministic exact score for non-binary trees (**not applied**: treeWAS 0011 does it with `sankoff`) | not fixed |
| 0003 | `ptree`: correct ACCTRAN/POSTORDER on non-binary trees | not fixed |
| 0004 | `ancestral.pml`: optional deterministic tie breaking (**not applied**: treeWAS 0007 does it itself) | not fixed (default unchanged) |

Reproducer `phangorn-reproducer.R` (star tree, polytomy, one internal edge, tied ML root), outputs before (upstream image) / after (reference image):

Run it in either image: `podman run --rm -v "$PWD":/work:z -w /work treewas-ref Rscript validation/patches/phangorn-reproducer.R`
(and with `treewas-reference`).

| call | before | after |
|---|---|---|
| `fitch` on the star tree, 6 calls | `1 2 1 1 1 2` (random resolution; exact score is 2) | unchanged (treeWAS 0011 avoids `fitch` on non-binary trees) |
| ACCTRAN states of the polytomy's parent and the polytomy (tips 0,0,1,1,0) | 1 and 1 (3 changes) | 0 and 0 (2 changes, most parsimonious) |
| ACCTRAN on `((a,b),c)` | `Error: Not a matrix.` | works |
| ML root state of `((a,b),(c,d))` tips 0,0,1,1, `set.seed(1..4)` | `2 2 2 1` (depends on the seed) | unchanged (treeWAS 0007 avoids the random choice; with the not-applied phangorn 0004 and `options(phangorn.ties = "first")`: `1 1 1`) |

(The last row's call: `ancestral.pml(pml(tree, data), type = "ml", return = "phyDat")`, root = first node after the tips.)

### 0001 `ptree` keeps a matrix

`tmp[tmp[,2] > Ntip(tree), ]` drops to a vector when exactly one edge leads to an internal node (two internal nodes), and
`acctran_traverse` throws; `ancestral.pars(type = "ACCTRAN")` / `pace()` fail.  `drop = FALSE`, as `acctran2` already does.  With it
treeWAS' MPR fallback for the phenotype becomes unreachable.

### 0002 `fitch` on multifurcating trees (not applied by the reference)

`fitch()` resolves non-binary trees with `multi2di(tree)` (random = TRUE): the score depends on the RNG state, and a binary
resolution can score lower than the multifurcating tree (star tree 0,0,1,1: 2 for the tree, 1 for `((a,b),(c,d))`).  Non-binary
trees now use `sankoff()` (unit costs; polytomies handled natively; ambiguous tips free), which returns the exact Fitch-Hartigan
score, per pattern or in total as requested.  (`parsimony()` already routes non-binary trees to `sankoff`.)

### 0003 `ptree` on multifurcating trees

The bit-parallel `Fitch::traverse` treats consecutive edge rows as the two children of a node: on non-binary trees nodes are
computed from other nodes' children; the reproducible symptom is a non-parsimonious reconstruction.  Non-binary trees now use an n-ary Fitch-Hartigan
down pass and the same ACCTRAN up pass; binary trees keep the fast path.  (MPR via `sankoffMPR` was not examined.)

### 0004 deterministic ML ties (not applied by the reference)

`ancestral.pml` picks hard states with `max.col()` (random ties, consumes the RNG).  `options(phangorn.ties = "first")` switches to
the first tied state with `max.col`'s tolerance (1e-5 of the row's largest value, compared with the running maximum); default
unchanged, so this is an additive, upstreamable feature; treeWAS 0007 no longer needs it.
