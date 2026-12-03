#!/bin/bash
cd "$(dirname "$0")/.."
for ds in example s100x10k; do for r in 1 2 3; do scripts/run_r.sh $ds "" r_$r; echo "$ds r_$r done"; done; done
scripts/run_r.sh s200x50k "" r_1; echo "s200x50k r_1 done"
