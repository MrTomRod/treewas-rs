# Performance

Benchmark of upstream R `treeWAS()` (R 4.5.2, treeWAS 1.0 unmodified, container `treewas-ref`)
against `treewas run --mode native` (release build, thin LTO), on synthetic data. Scripts to
reproduce the benchmark are in
[`validation/benchmark/`](https://github.com/MrTomRod/treewas-rs/blob/master/validation/benchmark/README.md)
(data and logs are not committed).

## Machine and conditions

- **Hardware / OS:** AMD Ryzen 7 7800X3D (8 cores / 16 threads, governor `powersave`), 30 GB RAM,
  Fedora 45, podman 6.2.1. One session, one seed per dataset; other jobs ran intermittently on the
  machine (load average about 1–2 outside the runs).
- **Memory cap:** 16 GB for both tools (R: `podman --memory=16g`; Rust: systemd scope
  `MemoryMax=16G`); a run that exceeds the cap is killed (OOM).
- **Metrics:** wall time for the whole process (GNU `time -v`; for R this includes about 2 s of
  start-up and package loading plus reading inputs); memory is peak resident set size (RSS).
- **Commands:** R: `treeWAS(snps, phen, tree, seed = 1)` with plots off and defaults (`10x` loci
  simulated, all three tests, parsimony, Bonferroni, `p = 0.01`); R is effectively single-threaded.
  Rust: `--mode native --seed 1 --threads {1,16}`, same defaults.
- **Repetitions:** median of 3 where a run took < 60 s, else one run.
- **"R chunked":** R's own `chunk.size` mechanism with the best value of a coarse sweep (single
  runs). It still simulates `10x` loci in total, but it **changes R's results** (see
  [Findings](#findings)), so it is a timing reference, not an equivalent computation.

## Results

| Data (individuals x loci) | Simulated loci | R default: time / memory | R chunked: time / memory | Rust 1 thread | Rust 16 threads | Speed-up vs R default (1 / 16 thr) | Speed-up vs R chunked (1 / 16 thr) |
|---|---|---|---|---|---|---|---|
| bundled example, 100 x 10,006 (9,230 analysed) | 92,300 | 8.0 s / 1.0 GB | 6.9 s / 747 MB (chunk 1000) | 0.21 s / 18 MB | 0.06 s / 18 MB | 38x / 134x | 33x / 114x |
| 100 x 10k | 100,000 | 7.2 s / 877 MB | 3.0 s / 459 MB (chunk 1000) | 0.19 s / 18 MB | 0.06 s / 20 MB | 38x / 120x | 16x / 50x |
| 200 x 50k | 500,000 | 55.8 s / 5.1 GB | 16.0 s / 1.4 GB (chunk 5000) | 1.67 s / 76 MB | 0.46 s / 91 MB | 33x / 121x | 10x / 35x |
| 500 x 100k | 1,000,000 | **OOM at 16 GB** | 61.5 s / 4.9 GB (chunk 10000) | 8.69 s / 212 MB | 2.18 s / 213 MB | — | 7x / 28x |
| 500 x 100k, 2% NA | 1,000,000 | not run (OOMs at this size) | 92.2 s / 5.4 GB (chunk 10000) | 8.16 s / 214 MB | 2.23 s / 213 MB | — | 11x / 41x |
| 500 x 100k, continuous phenotype | 1,000,000 | not run | 62.6 s / 4.9 GB (chunk 10000) | 8.72 s / 213 MB | 2.29 s / 213 MB | — | 7x / 27x |
| 1000 x 100k | 1,000,000 | not run | 132.3 s / 9.1 GB (chunk 10000) | 15.84 s / 404 MB | 4.08 s / 404 MB | — | 8x / 32x |
| 2000 x 200k | 2,000,000 | **OOM at 16 GB** (3 settings tried) | — | 59.68 s / 1.5 GB | 15.57 s / 1.5 GB | — | — |
| 5000 x 500k | 5,000,000 | not attempted | — | 399.4 s / 9.4 GB | 102.8 s / 9.4 GB | — | — |

("—": not run or did not finish.)

`--mode reference-r` (bit-reproducible with R's 80-bit sums) is 1.3–1.8x slower than `native` at
16 threads (for example 27.7 s vs 15.6 s at 2000 x 200k).

## Findings

- **R's limit is memory.** The default call needs 5.1 GB at 200 x 50k and does not fit in 16 GB at
  500 x 100k (killed after 78 s at 16.4 GB; input reading alone had taken 20 s). With `chunk.size`
  R completes, but time and memory depend strongly and non-monotonically on it: at 500 x 100k,
  `mem.lim = 16` (R chose chunk size 5556) took 211 s and 15.1 GB, chunk size 10000 took 39.7 s
  (`treeWAS()`) and 5.0 GB; at 1000 x 100k two chunk sizes were OOM-killed. 2000 x 200k could not
  be completed by R in any of three attempts (`read.table` + chunk 5000, `mem.lim = 16`,
  `data.table::fread` + chunk 5000). No R run hit the 30-minute timeout. The largest completed R run
  took 2.2 min (1000 x 100k, chunked).
- **Speed-up.** Where R ran unchunked, Rust is 33–38x faster on one thread and 120–134x on 16
  threads (whole process). Against the best chunked R it is 7–33x (1 thread) and 27–114x (16
  threads); the largest factors are at small sizes where R's fixed overhead dominates (absolute
  Rust times of 0.06–0.2 s there are partly process start-up). Rust native was never slower than R.
  Compute (without reading) scales 3.8–7.2x from 1 to 16 threads on this 8-core/SMT CPU.
- **Reading gzipped TSV input is the largest single stage for Rust at big sizes.** The gzip + TSV
  parse is single-threaded: 50 s of the 103 s at 5000 x 500k (16 threads), 8 s of 15.6 s at
  2000 x 200k, 1.0 s of 2.2 s at 500 x 100k. Hence end-to-end the 1 -> 16 thread gain is only
  3.2–4.0x on gzipped TSV inputs. Parquet input decodes in parallel across `--threads` (see
  [Input reading (Parquet vs TSV)](#input-reading-parquet-vs-tsv)).
- **Chunked R is not the same computation.** With `chunk.size`, R's null distribution and threshold
  are per chunk and the reported significant set is a union over chunks: e.g. at 500 x 100k with
  chunk 10000, 16 terminal hits vs 10 for Rust (and 10 for R with `mem.lim = 16`); simultaneous
  thresholds 3.495 vs 5. Rust, R with `mem.lim = 16` and the planted truth agree there (10 of 10 in
  every test).
- **Agreement where R ran unchunked** (example, 100 x 10k, 200 x 50k): thresholds within 0–10%;
  every locus R calls significant is also called by Rust, which calls slightly more in `subsequent`
  (10 vs 9 at 100 x 10k, 8 vs 6 at 200 x 50k) through a slightly lower threshold; all 10 planted
  loci are recovered in the union by both tools. The runs use different RNGs (`native` mode), so
  they are not expected to be identical.
- For the continuous phenotype neither tool recovered any planted locus (the signal is weak against
  the Bonferroni threshold of 10^6 null loci; Rust reports 0 significant loci, chunked R 2/1/1
  other loci): that dataset validates timing only, not power.

## Input reading (Parquet vs TSV)

With the default `parquet` feature, genotype matrices stored as Apache Parquet are decoded in
parallel directly into the column-major `u8` buffer using `--threads`. On the 2,000 individuals x
200,000 loci dataset at 16 threads:

| Input format | Layout | Read time (16 threads) | Peak memory |
|---|---|---|---|
| Gzipped TSV | wide (individuals x loci) | ~8 s | — |
| Parquet | wide (individuals x loci) | 1.4 s | 829 MB |
| Parquet (`--transpose`) | transposed (loci x individuals) | 0.5 s | 501 MB |

Storing the smaller dimension in columns (loci in rows, individuals in columns, read with
`--transpose`) avoids Parquet schema metadata overhead for wide matrices and reduces both read time
and peak memory (see [Parquet inputs](usage/inputs.md#parquet-inputs)).

## Null simulation planning

Null planning uses an `O(k log k)` interval tip-sum check rather than materialising the full tip
vector during polymorphism checks. On a 59,353-tip tree with 50,000 simulated loci, this reduced
the null planning stage from **243 s to 0.32 s** with bit-identical results.

## Tree preprocessing on large and deep trees

`reorder(pruningwise)`, `drop_tips`, `collapse_singles` and the midpoint rooting of an unrooted tree
with support labels used `O(N^2)` time or memory in `1.1.0` (literal ports of the `ape` loops and a
dense bitset per node for the label transfer). They now run in `O(N)` / `O(N log N)` and produce
the same trees. Measured (one run each, `examples/bench_tree`, release build):

| Case | `v1.1.0` | now |
|---|---|---|
| `reorder(pruningwise)`, 50,000-tip caterpillar | 5.96 s | 0.010 s |
| `midpoint`, 50,000-tip unrooted caterpillar | 0.60 s | 0.062 s |
| `midpoint`, 60,000-tip unrooted tree with bootstrap labels | 1.56 s, 1.80 GB peak RSS | 0.076 s, 46 MB |
| `drop_tips`, 50 % of a 50,000-tip caterpillar | 0.89 s | 0.044 s |

Now also measured at 1,000,000 tips: `reorder(pruningwise)` 0.73 s, `drop_tips` of 50 % 0.66 s, and
a 500,000-tip labelled midpoint 1.2 s with 395 MB peak RSS (process total, including parsing).

## Limitations

One machine, one session, one seed per dataset, and synthetic data (coalescent trees, a simple
homoplasy model, planted loci that copy the phenotype); real data have other substitution-count
distributions, which change the cost of the null simulation in both tools. The `chunk.size` sweep
was coarse, single runs except where stated, so "R chunked" is the best value tried, not an
optimum. The CPU governor was `powersave`, and Rust 16-thread times at the smallest sizes are the
least stable (first-rep outliers 0.10 vs 0.06 s). R's input reading used base `read.table` (a
faster reader would shorten R's whole-process time, not `treeWAS()` time). Peak memory is the
process's maximum RSS; for OOM-killed runs it is the value at the kill. Rust memory was not
profiled further. The runs are not checked against R beyond the comparison above; no extrapolation
beyond the measured sizes is made.
