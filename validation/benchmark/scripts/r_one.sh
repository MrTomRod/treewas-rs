#!/bin/bash
cd "$(dirname "$0")/.."
scripts/run_r.sh "$@"; echo "$1 $3 done" >> logs/r_ladder.log
