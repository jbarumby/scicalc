#!/usr/bin/env bash
set -euo pipefail
s37=$(cd -- "$1" && pwd)
s41=$(cd -- "$2" && pwd)
cd -- "$(dirname -- "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD:$s41:$s37${PYTHONPATH:+:$PYTHONPATH}"
sha256sum --quiet -c SHA256SUMS
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
d=NUMERIA_V186S42
for mode in normal optimized; do
  flags=()
  if [[ $mode == optimized ]]; then flags=(-O); fi
  python "${flags[@]}" -m "$d.progression" --s37-root "$s37" --s41-root "$s41" --out "$scratch/physical.json"
  cmp "$scratch/physical.json" "$d/SCHUR_PROGRESS.json"
  if [[ $# == 4 ]]; then
    python "${flags[@]}" -m "$d.geometry" "$3" "$4" "$s37/NUMERIA_V186S32/sources/v97-prepared.zip" > "$scratch/geometry.json"
    cmp "$scratch/geometry.json" "$d/HISTORICAL_GEOMETRY.json"
  elif [[ $# != 2 ]]; then
    exit 2
  fi
  python "${flags[@]}" -m unittest -v "$d.test_s42"
done
