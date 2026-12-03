#!/bin/bash
# Rust timings: native @16 and @1 threads (3 reps if first rep < 60 s), reference-r once (16 threads).
cd "$(dirname "$0")/.."
datasets=${@:-"example s100x10k s200x50k s500x100k na500x100k c500x100k s1000x100k s2000x200k s5000x500k"}
for ds in $datasets; do
  for thr in 16 1; do
    scripts/run_rust.sh $ds native $thr native_t${thr}_1
    w=$(python3 scripts/summ.py out/$ds/native_t${thr}_1/stderr.log | python3 -c "import sys,ast;print(ast.literal_eval(sys.stdin.read())['wall'])")
    echo "$ds native t$thr rep1 wall=$w"
    if python3 -c "import sys;sys.exit(0 if $w<60 else 1)"; then
      for r in 2 3; do scripts/run_rust.sh $ds native $thr native_t${thr}_$r; done
    fi
  done
  scripts/run_rust.sh $ds reference-r 16 refr_t16_1
  echo "$ds reference-r done"
done
