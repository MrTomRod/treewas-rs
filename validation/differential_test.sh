#!/bin/sh
# Randomised differential test of the Rust CLI against R (needs podman and both images; NOT part of `cargo test`).
#
#   [DIFF_BIN=path/to/treewas] validation/differential_test.sh [N] [workdir]
#
# N random datasets (default 140, spread over the profiles binary, binaryL, unrooted, multi, cont, cat, mixed) are
# generated and run through
#   * upstream R   (image treewas-ref)        -> compared with `treewas run --mode upstream-r`
#   * reference R  (image treewas-reference)  -> compared with `--mode reference-r`, and statistically with `--mode native`
# and a summary table is printed (see differential/compare.py for the classification).
# Build first: cargo build --release -p treewas-cli; images: validation/README.md.
set -e
cd "$(dirname "$0")/.."
N=${1:-140}
WORK=${2:-scratch/differential}
PER=$(( (N + 6) / 7 ))
mkdir -p "$WORK"
for profile in binary binaryL unrooted multi cont cat mixed; do
  for spec in "treewas-ref upstream" "treewas-reference reference"; do
    set -- $spec
    podman run --rm -v "$PWD":/work:z -w /work -e DIFF_TAG="$2" "$1" \
      Rscript validation/differential/gen_and_run.R "$WORK/$profile" 1 "$PER" "$profile" > "$WORK/$profile.$2.log" 2>&1
  done
done
python3 - "$WORK" <<'PY'
import sys, os, json
# the case dirs of all profiles in one root, prefixed by profile
root = sys.argv[1]
flat = os.path.join(root, "all"); os.makedirs(flat, exist_ok=True)
for prof in sorted(os.listdir(root)):
    p = os.path.join(root, prof)
    if prof == "all" or not os.path.isdir(p): continue
    for c in sorted(os.listdir(p)):
        link = os.path.join(flat, f"case_{prof}_{c}")
        if not os.path.exists(link): os.symlink(os.path.abspath(os.path.join(p, c)), link)
PY
python3 validation/differential/compare.py "$WORK/all" ${DIFF_BIN:-}
