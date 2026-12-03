#!/bin/sh
# Regenerate the fixed-R fixtures (crates/treewas/tests/fixtures/pipeline_fixed) with the patches in validation/patches/.
# Usage (repository root): validation/gen_fixtures_fixed.sh [dataset ...]
set -e
cd "$(dirname "$0")/.."
tmp=$(mktemp -d scratch/patched.XXXXXX 2>/dev/null || mktemp -d)
cp -r ref/treeWAS "$tmp/treeWAS"
names=""
for p in validation/patches/*.patch; do
  patch -p1 -d "$tmp/treeWAS" -i "$PWD/$p"
  names="$names,$(basename "$p")"
done
podman run --rm -v "$PWD":/work:z -v "$PWD/$tmp/treeWAS":/patched:ro,z -w /work \
  -e TREEWAS_PATCHED_SRC=/patched -e "TREEWAS_PATCHES=${names#,}" \
  treewas-ref Rscript validation/gen_fixtures.R "$@"
rm -rf "$tmp"
