# Method

For the full statistical description of treeWAS and the score equations, see the upstream wiki page
[1. How treeWAS Works](https://github.com/caitiecollins/treeWAS/wiki/1.-How-treeWAS-Works) and
Collins & Didelot (2018),
[doi:10.1371/journal.pcbi.1005958](https://doi.org/10.1371/journal.pcbi.1005958).

!!! note "Upstream wiki vs this port"
    The upstream treeWAS wiki describes the unpatched R package. Where it conflicts with this
    port's behaviour (such as the upstream bugs fixed in `native` and `reference-r` modes, or
    native-mode p-values), [Differences from R treeWAS](differences.md) takes precedence.

## Overview

Given a phylogenetic tree, a phenotype (binary, continuous, discrete or categorical) and a binary
genotype matrix:

```mermaid
flowchart LR
    IN["Inputs<br/>SNPs, phenotype, tree"]
    ASR["Ancestral state<br/>reconstruction"]
    REAL["Real scores<br/>terminal, simultaneous, subsequent"]
    SIM["Null simulation<br/>(default 10x loci on tree)"]
    NULL["Null scores<br/>same three tests"]
    SIG["Thresholds, p-values<br/>&amp; significant loci"]

    IN --> ASR
    IN --> SIM
    ASR --> REAL
    SIM --> NULL
    REAL --> SIG
    NULL --> SIG
```

1. **Ancestral states.** Genotypes of every locus and the phenotype are reconstructed at the
   internal nodes of the tree.
2. **Three association scores per locus.**
   - **Terminal** (score 1): association of genotype and phenotype across the tips only.
   - **Simultaneous** (score 2): sums over branches on which genotype and phenotype change together,
     with sign for the direction.
   - **Subsequent** (score 3): for every branch, an estimate of how much of the branch genotype and
     phenotype spend in the same state, from the states at its two ends; summed over branches.
     Every branch counts equally (branch lengths are not used), as in the R package.
   Scores are signed: a positive sign means allele 1 goes with the higher phenotype value, a
   negative sign the opposite.
3. **Null distribution.** By default, `10x` as many loci as in the empirical dataset are simulated
   on the same tree. Each simulated locus draws a root state and a number of substitutions in
   proportion to the Fitch parsimony counts of the real loci (or a user-supplied distribution),
   places substitutions on branches with probability proportional to branch length, receives the
   missing-data pattern of the real loci, and is scored with the same three tests. A simulated
   locus whose minor allele occurs in fewer than `max(1, n_tips * poly_threshold)` individuals
   (`--poly-threshold`, default `0.01`, matching R's hardcoded `polyThres = 0.01`) is drawn again,
   so the null consists of loci that are polymorphic at that level; real loci are not filtered this
   way.
4. **Threshold and significance.** By default (`--p-value-correct bonf`), the threshold for each
   test is the `1 - p/L` quantile of the absolute null scores (where `p` is `--p-value` and `L` is
   the number of analysed loci), and a locus is significant if the absolute value of its score
   exceeds the threshold. With `--p-value-correct bh` or `by`, step-up FDR control is applied per
   test to the per-locus p-values at level `q <= p` (see
   [Step-up FDR corrections](differences.md#step-up-fdr-corrections-bh-by)). A locus can be
   significant in one test and not in another; `combined` is the union across tests.

!!! note "The threshold depends on the seed"
    With the defaults (`--p-value 0.01`, Bonferroni, 10 simulated loci per real locus) the
    threshold lies 90% of the way from the second-largest to the largest null score, so it is an
    extreme value of the simulation and varies between seeds. In a check with 20 seeds on three
    datasets (the bundled example, 200 x 50,000 and 500 x 100,000 synthetic), thresholds moved by
    10 to 30% between seeds and one or two borderline loci per test entered or left the significant
    set, while the planted loci were found in every run. Simulating 100 times the loci
    (`--n-snps-sim`) narrowed this only partly. Treat loci close to the threshold as borderline.

## Specifics of this port

- **Reconstruction methods supported:** parsimony with ACCTRAN (default) or maximum likelihood (`ml`)
  for real genotypes, simulated genotypes and discrete/categorical phenotypes; Brownian-motion ML
  (`fastAnc`) for continuous phenotypes.
- **Multiple testing:** Bonferroni correction (`bonf`, default) divides by the number of analysed
  loci `L` only, not by `L x 3` tests (matching R's `n.tests = 1`). Step-up FDR control is
  available via `--p-value-correct bh` (Benjamini–Hochberg) and `by` (Benjamini–Yekutieli); see
  [Step-up FDR corrections](differences.md#step-up-fdr-corrections-bh-by). See
  [Kept as in R although questionable](differences.md#kept-as-in-r-although-questionable) for notes
  on R's literal `--p-value-correct fdr` branch and missing-genotype handling.
- **Differences from R:** fixed upstream bugs, native-mode Monte-Carlo p-values and random number
  streams, and features not ported are detailed in [Differences from R treeWAS](differences.md) and
  [Modes](modes.md).
