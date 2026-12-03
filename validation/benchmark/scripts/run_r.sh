#!/bin/bash
# usage: run_r.sh <dataset> [mem.lim GB] [tag] [chunk.size]  -- runs upstream R under podman -e READER --memory=16g, 30 min timeout, GNU time -v inside the container
cd "$(dirname "$0")/.."
name=$1; ml=$2; tag=${3:-r}
o=out/$name/$tag; mkdir -p $o
src=data/$name; [ -d "$src" ] || src=../../validation/datasets/$name
mounts="-v $PWD/bin:/bench/bin:ro,z -v $PWD/scripts:/bench/scripts:ro,z -v $PWD/$o:/bench/out:z -v $(realpath $src):/bench/data:ro,z"
podman rm -f bench_r >/dev/null 2>&1
/usr/bin/time -f "HOST_WALL_S %e" podman run --rm --name bench_r -e READER --memory=16g --memory-swap=16g $mounts treewas-ref \
  /bench/bin/gtime -v timeout 1800 Rscript /bench/scripts/run_r.R /bench/data /bench/out "$ml" "$4" > $o/stdout.log 2> $o/stderr.log
echo "podman_exit $?" >> $o/stderr.log
podman inspect bench_r >/dev/null 2>&1 || true
