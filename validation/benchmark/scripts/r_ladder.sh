#!/bin/bash
# upstream R ladder, sequential, nothing else running. Args to run_r.sh: dataset mem.lim tag chunk.size
cd "$(dirname "$0")/.."
step() { scripts/run_r.sh "$@"; echo "$1 $3 done $(date +%T)" >> logs/r_ladder.log; }
step s200x50k "" r_2; step s200x50k "" r_3
step s500x100k "" r_default                 # no chunking: expect OOM at 16 GB
step s500x100k 16 r_ml16                    # R's documented mem.lim mechanism
step s500x100k "" r_chunk 20000             # manual chunk.size (~10 M cells / chunk, what fitted at 200x50k)
step na500x100k "" r_chunk 20000
step c500x100k "" r_chunk 20000
step s1000x100k "" r_chunk 10000
step s2000x200k "" r_chunk 5000             # 30 min timeout
