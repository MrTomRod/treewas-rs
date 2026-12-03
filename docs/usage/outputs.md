# Output files

`--out` selects where `treewas run` writes its outputs:

- `--out results/` (a trailing `/` or an existing directory) creates the directory if needed and
  writes files inside it (`results/loci.tsv`, `results/significant.tsv`, ...).
- Any other value is used as a file prefix (`--out run1` writes `run1.loci.tsv`,
  `run1.significant.tsv`, ...).

All tables are tab-separated and use `NA` for missing values.

## Files written

| File | Content |
|---|---|
| `loci.tsv` | One row per analysed locus. Columns: `locus`, `index` (1-based position among the analysed loci), then for each test run `<test>.score`, `<test>.p_value`, `<test>.q_value` (only with `--p-value-correct bh` or `by`), `<test>.significant` (`0`/`1`; membership in the test's significant set, i.e. `abs(score) > threshold` up to the native tie tolerance), and `significant_any`. |
| `significant.tsv` | Loci significant in at least one test (matching R's `write.treeWAS` table). Columns: `name`, `locus`, `score.<test>`, `p.value.<test>`, `q.value.<test>` (only with `--p-value-correct bh` or `by`; `NA` where the locus is not significant in that test), followed by contingency counts: for binary phenotypes `G1P1`, `G0P0`, `G1P0`, `G0P1` (genotype / phenotype); for categorical phenotypes `G0P<level>`, `G1P<level>` per level. |
| `summary.json` | Version, settings actually used (`mode`, `seed`, `tests`, `poly_threshold`, and the other options), data summary (counts, removed individuals/loci, the `n.subs` distribution, phenotype kind), threshold, minimum p-value and significant loci per test, combined significant loci, pairwise summary, warnings, notices, and the list of files written. |
| `tree.nwk` | The processed tree (midpoint-rooted if needed, individuals without data removed, negative lengths zeroed, internal nodes named `NODE_<id>`). |
| `phen_rec.tsv` | Columns `node`, `value`: reconstructed phenotype at every tip and internal node (written only if the `simultaneous` or `subsequent` test ran). |
| `null_scores.tsv` | Written only with `--write-null`: `index`, then one column of null scores per test. |
| `pairwise.<k>.<a>_<b>.tsv` | Categorical phenotypes only (unless `--no-pairwise`): post-hoc test of each pair of levels on the significant loci. Columns: `locus`, `index`, `pw.sig` (number of tests significant for this pair), `<test>.score`, `<test>.p_value`, `<test>.q_value` (only with `--p-value-correct bh` or `by`), `<test>.significant` per test, and the contingency counts of the pair. |

## Scores, p-values and interpretation

- Scores are signed: a positive sign means allele `1` goes with the higher phenotype value, a
  negative sign the opposite.
- P-values in `native` mode are Monte-Carlo p-values `(1 + #{null >= score}) / (n_null + 1)` rather
  than R's `1 - ecdf` (see
  [Deliberate differences in native mode](../differences.md#deliberate-differences-in-native-mode)).
- With `--p-value-correct bh` or `by`, adjusted q-values are added to `loci.tsv`, `significant.tsv`
  and any `pairwise.*.tsv` tables, and the reported `threshold` is set so that
  `abs(score) > threshold` reproduces the exact `{q <= --p-value}` set (see
  [Step-up FDR corrections](../differences.md#step-up-fdr-corrections-bh-by)).
- Plots are not produced by `treewas-rs`. For guidance on interpreting treeWAS scores, thresholds,
  significant sets and contingency counts, see the upstream wiki page
  [4. Interpreting Output](https://github.com/caitiecollins/treeWAS/wiki/4.-Interpreting-Output).

## Warnings and notices

Diagnostic messages are written to stderr and recorded under `warnings` and `notices` in
`summary.json` (and on `res.warnings` / `res.notices` in Python). In addition to cleaning and
reconstruction notices, `treewas-rs` emits:

- **Monte Carlo resolution warning (`bh` / `by` in `native` mode):** when the p-value floor
  `1 / (N + 1)` is too coarse to reject a single locus at `q <= --p-value` (i.e.
  `ceil(m * c / ((N + 1) * level)) > 1`), `treewas` warns how many floor-level hits are required
  and suggests a minimum `--n-snps-sim` to allow rejecting a single locus.
- **Low minor-allele-frequency warning (`--poly-threshold`):** when one or more analysed
  polymorphic real loci have minor-allele count below `ceil(n_tips * poly_threshold)`, `treewas`
  warns that the null simulation's polymorphism filter may not match rare variants and suggests
  lowering `--poly-threshold`.
- **Extension and ignored-option notices:** using `--p-value-correct bh`/`by` or a non-default
  `--poly-threshold` in `reference-r` / `upstream-r` mode logs a notice that the option is a
  `treewas-rs` extension not present in R `treeWAS()`; combining `bh`/`by` with
  `--p-value-by density` logs a notice that `density` is ignored.
