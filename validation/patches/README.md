# Patches to the reference R package

Patches against Collins' `treeWAS` (`ref/treeWAS`, upstream commit `f44fe94`), as `git format-patch` output.  They are
**not** applied to `ref/treeWAS` itself (the working tree stays at upstream; the image installs upstream).  Fixtures from
patched R live next to the upstream ones in `crates/treewas/tests/fixtures/pipeline_fixed/` (see
`validation/FIXTURES.md`).  The Rust default implements the patched ("fixed R") behaviour, `strict_r` the upstream one.
The same commit is on branch `fix/consistent-ambiguous-asr` of the `ref/treeWAS` clone (ready for an upstream PR).

## 0001-consistent-ambiguous-asr.patch  (`R/reconstruct.R`)

**Symptom.** Two inconsistencies in `get.ancestral.pars()` (parsimony / ACCTRAN reconstruction of SNPs):

1. *Storage type changes the result.*  The real SNP matrix is numeric, the simulated one (`snp.sim`) is logical.  For logical
   input the code applies `as.logical()` to the reconstruction, which turns every fractional (ambiguous) value into `TRUE`.
   The same ambiguous node is 0.5 for a real locus and 1 for a simulated locus, so the null distribution of the
   simultaneous and subsequent scores is computed with a different reconstruction than the observed scores.
2. *Asymmetric treatment of missing data.*  NA is a third state of the reconstruction and the node value is the raw column 2
   ("state 1") of the normalised state set: `{1,NA}` gives 1/2 but `{0,NA}` gives 0, and `{0,1,NA}` gives 1/3.

Also (third hunk, `asr(type = "ML")`): for logical input the hard ML states were coded with
`as.numeric(as.factor(.)) - 1`, which depends on which states occur in the matrix (a matrix in which only state 1 is
reconstructed became all `FALSE`).  Now `snps.levels[snps.rec]`, as the numeric branch does.  No fixture is affected.

**Reproducer** (`0001-reproducer.R`; tree `((a,b),(c,d))`, value at the root, five columns, the matrix contains NA so
NA is a state for all columns):

| tips | numeric before | logical before | numeric after | logical after |
|---|---|---|---|---|
| 0,0,1,1   | 0.5 | TRUE | 0.5 | 0.5 |
| 1,1,NA,NA | 0.5 | TRUE | 1   | 1   |
| 0,0,NA,NA | 0   | FALSE| 0   | 0   |
| 0,1,NA,NA | 1/3 | TRUE | 0.5 | 0.5 |
| 0,1,1,1   | 1   | TRUE | 1   | 1   |

**Fix.** The value of a node is the weight of state 1 among the non-missing states of its normalised ACCTRAN set,
`p1 / (p0 + p1)` (`{0}→0, {1}→1, {0,1}→1/2, {1,NA}→1, {0,NA}→0, {0,1,NA}→1/2`; `{NA}` stays `NA`; without NA nothing
changes; observed tips are returned unchanged).  The logical conversion is applied only if the reconstruction is hard
(`0/1/NA`), so numeric and logical input give identical values.  The phenotype branch (no NA, no logical conversion) and
the discrete-ML branches (hard states) are unaffected.

Regenerate fixtures: `validation/gen_fixtures_fixed.sh`.
