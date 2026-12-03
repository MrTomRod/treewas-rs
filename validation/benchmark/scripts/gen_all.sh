#!/bin/bash
# Generates all synthetic benchmark datasets under data/ (reproducible: fixed seeds).
cd "$(dirname "$0")/.."
gen() { # name n L seed ptype na assoc
  local name=$1 n=$2 L=$3 seed=$4 ptype=$5 na=$6 assoc=$7 d=data/$1
  [ -f $d/snps.tsv.gz ] && return
  podman run --rm -v "$PWD":/b:z treewas-ref Rscript /b/scripts/gen_tree.R $n $seed /b/$d
  uv run --with numpy python scripts/gen_data.py $d $n $L $seed $ptype $na $assoc
}
gen s100x10k    100   10000  11 binary     0    10
gen s200x50k    200   50000  12 binary     0    10
gen s500x100k   500   100000 13 binary     0    10
gen s1000x100k  1000  100000 14 binary     0    10
gen s2000x200k  2000  200000 15 binary     0    10
gen s5000x500k  5000  500000 16 binary     0    10
gen c500x100k   500   100000 17 continuous 0    5
gen na500x100k  500   100000 18 binary     0.02 10
