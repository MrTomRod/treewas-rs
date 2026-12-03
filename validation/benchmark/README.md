# Benchmark scripts

Scripts that produced the table in the top-level README ([Performance](../../README.md#performance)): upstream R `treeWAS()`
(image `treewas-ref`) against `treewas run --mode native`. Data, logs and raw outputs are **not** committed; they are
regenerated here (all generators use fixed seeds).

Needs: podman with the image `treewas-ref` (see [`../README.md`](../README.md)), `uv` (numpy is pulled in by `uv run --with`),
python3, systemd (`systemd-run --user --scope` caps the Rust runs at 16 GB, like `podman --memory=16g` does for R), GNU time.
Run everything from this directory; the scripts `cd` to it.

```sh
cd validation/benchmark
mkdir -p bin logs
cargo build --release -p treewas-cli --manifest-path ../../Cargo.toml
cp ../../target/release/treewas bin/treewas
cp /usr/bin/time bin/gtime                    # GNU time (-v); copied so it can be bind-mounted into the container

scripts/gen_all.sh                            # data/<name>/{snps.tsv.gz,phen.tsv,tree.nwk}; 'example' is validation/datasets/example
scripts/run_rust.sh s100x10k native 16 native_t16_1    # one Rust run   -> out/s100x10k/native_t16_1/
scripts/run_r.sh    s100x10k "" r_1                    # one R run (args: dataset, mem.lim GB or "", tag, chunk.size)
scripts/run_r.sh    s100x10k "" rc1000_1 1000          # R with chunk.size = 1000
scripts/rust_ladder.sh                        # all Rust runs (16 and 1 thread, reference-r); optional dataset names as arguments
scripts/r_small.sh; scripts/r_ladder.sh; scripts/r_ladder2.sh; scripts/r_ladder3.sh; scripts/r_ladder4.sh   # R runs, in the order executed
python3 scripts/collect.py; python3 scripts/table.py; python3 scripts/compare.py   # results.json, tables, agreement with R
```

Datasets (`gen_all.sh`, `gen_tree.R`, `gen_data.py`): `ape::rcoal` trees, simple homoplasy model, binary phenotype from
Brownian motion on the tree with 10 planted loci (continuous: 5; one set with 2 % NA). Sizes 100 x 10k to 5000 x 500k.
The ladders take hours at the large sizes (R's 500 x 100k+ runs and the 5000 x 500k Rust run are the longest) and need
well over 16 GB of free RAM to be meaningful: run on an otherwise idle machine. The `scripts/r_ladder*.sh` runs that OOM do so by design.
