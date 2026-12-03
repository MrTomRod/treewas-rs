#!/bin/bash
# chunk.size sweep for upstream R (timing only)
cd "$(dirname "$0")/.."
step() { scripts/run_r.sh "$@"; echo "$1 $3 done $(date +%T)" >> logs/r_ladder.log; }
step s100x10k "" r_chunk1000 1000
step s100x10k "" r_chunk5000 5000
step s200x50k "" r_chunk1000 1000
step s200x50k "" r_chunk2500 2500
step s500x100k "" r_chunk2000 2000
step s500x100k "" r_chunk5000 5000
step s500x100k "" r_chunk10000 10000
step s1000x100k "" r_chunk2000 2000
step s1000x100k "" r_chunk5000 5000
step s1000x100k "" r_chunk20000 20000
