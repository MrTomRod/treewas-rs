#!/bin/bash
cd "$(dirname "$0")/.."
step() { scripts/run_r.sh "$@"; echo "$1 $3 done $(date +%T)" >> logs/r_ladder.log; }
READER=fread step s2000x200k "" r_chunk_fread 5000
step s100x10k "" r_chunk2000 2000
step s200x50k "" r_chunk5000 5000
step s200x50k "" r_chunk20000 20000
