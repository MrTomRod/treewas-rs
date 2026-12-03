#!/bin/bash
cd "$(dirname "$0")/.."
step() { scripts/run_r.sh "$@"; echo "$1 $3 done $(date +%T)" >> logs/r_ladder.log; }
step s200x50k "" r_chunk10000 10000          # same data as the unchunked runs, chunked: isolates the effect of chunking on R time
READER=fread step s2000x200k "" r_chunk_fread 5000
step s2000x200k 16 r_ml16
