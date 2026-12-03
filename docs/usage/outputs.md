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
| `loci.tsv` | One row per analysed locus. Columns: `locus`, `index` (1-based position among the analysed loci), then for each test run `<test>.score`, `<test>.p_value`, `<test>.significant` (`0`/`1`; `abs(score) > threshold`), and `significant_any`. |
| `significant.tsv` | Loci significant in at least one test (matching R's `write.treeWAS` table). Columns: `name`, `locus`, `score.<test>`, `p.value.<test>` (`NA` where the locus is not significant in that test), followed by contingency counts: for binary phenotypes `G1P1`, `G0P0`, `G1P0`, `G0P1` (genotype / phenotype); for categorical phenotypes `G0P<level>`, `G1P<level>` per level. |
| `summary.json` | Version, settings actually used (mode, seed, tests, options), data summary (counts, removed individuals/loci, the `n.subs` distribution, phenotype kind), threshold, minimum p-value and significant loci per test, combined significant loci, pairwise summary, warnings, notices, and the list of files written. |
| `tree.nwk` | The processed tree (midpoint-rooted if needed, individuals without data removed, negative lengths zeroed, internal nodes named `NODE_<id>`). |
| `phen_rec.tsv` | Columns `node`, `value`: reconstructed phenotype at every tip and internal node (written only if the `simultaneous` or `subsequent` test ran). |
| `null_scores.tsv` | Written only with `--write-null`: `index`, then one column of null scores per test. |
| `pairwise.<k>.<a>_<b>.tsv` | Categorical phenotypes only (unless `--no-pairwise`): post-hoc test of each pair of levels on the significant loci. Columns: `locus`, `index`, `pw.sig` (number of tests significant for this pair), `<test>.score`, `<test>.p_value`, `<test>.significant` per test, and the contingency counts of the pair. |

## Scores, p-values and interpretation

- Scores are signed: a positive sign means allele `1` goes with the higher phenotype value, a
  negative sign the opposite.
- P-values in `native` mode are Monte-Carlo p-values `(1 + #{null >= score}) / (n_null + 1)` rather
  than R's `1 - ecdf` (see
  [Deliberate differences in native mode](../differences.md#deliberate-differences-in-native-mode)).
- Plots are not produced by `treewas-rs`. For guidance on interpreting treeWAS scores, thresholds,
  significant sets and contingency counts, see the upstream wiki page
  [4. Interpreting Output](https://github.com/caitiecollins/treeWAS/wiki/4.-Interpreting-Output).
