#!/bin/bash
# usage: run_rust.sh <dataset> <mode native|reference-r> <threads> <tag> [extra args]
# GNU time -v inside a systemd scope capped at 16 GB (no swap); 30 min timeout.
cd "$(dirname "$0")/.."
name=$1; mode=$2; thr=$3; tag=$4; shift 4
o=out/$name/$tag; mkdir -p $o
src=data/$name; [ -d "$src" ] || src=../../validation/datasets/$name
snps=$src/snps.tsv.gz; [ -f $snps ] || snps=$src/snps.tsv
systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 \
  bin/gtime -v timeout 1800 bin/treewas run --mode $mode --seed 1 --threads $thr "$@" \
  --snps $snps --phen $src/phen.tsv --tree $src/tree.nwk --out $o/res/ > $o/stdout.log 2> $o/stderr.log
echo "exit $?" >> $o/stderr.log
