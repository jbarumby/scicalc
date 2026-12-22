#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$root"
sha256sum --quiet -c SHA256SUMS
python -O verify.py
cd "$tmp"
if [[ -f "$root/NUMERIA_V186_M31.zip" ]]; then
  echo "bc29d1633f8ec560dfda1736c466ac4280fcd2b9a615ea1e65d9c55851aa45af  $root/NUMERIA_V186_M31.zip" | sha256sum --quiet -c -
  python -m zipfile -e "$root/NUMERIA_V186_M31.zip" .
  base="$tmp/NUMERIA_V186_M31"
else
  base=$(realpath "$root/../NUMERIA_V186_M31")
fi
echo "b3099a4ab4f828821102bedd6e82ec19bc6209d44513da6fdc23bd4228c9ace7  $base/SHA256SUMS" | sha256sum --quiet -c -
(cd "$base" && sha256sum --quiet -c SHA256SUMS)
for n in 37 41 42 43 44; do
  z="$base/$n.zip"
  if [[ ! -f "$z" ]]; then
    z="$base/../NUMERIA_V186S$n.zip"
    if (( n<=42 )); then z="$base/../NUMERIA_V186S$n/NUMERIA_V186S$n.zip"; fi
  fi
  cp "$z" "$n.zip"
done
sha256sum -c "$base/INPUTS.sha256"
for n in 37 41 42 43 44; do python -m zipfile -e "$n.zip" "s$n"; done
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$root:$base:$tmp/s37:$tmp/s41:$tmp/s42:$tmp/s43:$tmp/s44"
for mode in normal optimized; do
  opt=()
  if [[ $mode == optimized ]]; then opt=(-O); fi
  python "${opt[@]}" -m unittest -v test_m45 test_m31
  if [[ ${1:-} == --tests ]]; then continue; fi
  for p in 0 1; do
    python "${opt[@]}" "$root/m45.py" "$p" "sector-$p.json" > "sector-$p.log" &
    ids[$p]=$!
  done
  for p in 0 1; do
    wait "${ids[$p]}"
    for ext in log json; do cmp "sector-$p.$ext" "$root/sector-$p.$ext"; done
    echo "OK $mode $p"
  done
done
