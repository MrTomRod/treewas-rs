# Quick start

The repository includes a small simulated dataset under
[`validation/datasets/small_binary/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/datasets/small_binary):
30 individuals, 300 loci, and five loci associated with a binary phenotype
(`L0034`, `L0113`, `L0144`, `L0184`, `L0250`).

## CLI

After [building the CLI](install.md#command-line-tool-treewas):

```sh
target/release/treewas run \
    --snps  validation/datasets/small_binary/snps.tsv \
    --phen  validation/datasets/small_binary/phen.tsv \
    --tree  validation/datasets/small_binary/tree.nwk \
    --out   results/ --seed 1
```

Log output (written to stderr; pass `-q` for warnings and errors only):

```text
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

`results/significant.tsv` (columns aligned here for display; the file is tab-separated):

```text
name   locus  score.terminal  score.simultaneous  score.subsequent    p.value.terminal       p.value.simultaneous   p.value.subsequent     G1P1  G0P0  G1P0  G0P1
L0034  34     1               7.5                 0.896551724137931   0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  11    19    0     0
L0113  113    1               7.5                 0.896551724137931   0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  11    19    0     0
L0144  144    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
L0184  184    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
L0250  250    -1              -7.5                -0.896551724137931  0.0003332222592469177  0.0003332222592469177  0.0003332222592469177  0     0     19    11
```

Running the same command with `--mode reference-r` gives thresholds 2.9500, 0.7299 and 0.5933 for
the simultaneous, subsequent and terminal tests and the same five loci: the null distributions
differ because the random numbers differ (see [Modes](modes.md)).

## Next steps

- [Inputs](usage/inputs.md) for file formats, missing values and cleaning rules.
- [Output files](usage/outputs.md) for all files written under `--out`.
- [Options](usage/options.md) for the full set of CLI flags.
- [Python](usage/python.md) to run the same analysis from Python with pandas or numpy.
- [Rust library](usage/rust.md) to call the pipeline directly from Rust.
