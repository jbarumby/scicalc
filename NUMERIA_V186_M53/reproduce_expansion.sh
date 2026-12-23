#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$root"
sha256sum --quiet -c SHA256SUMS
python -O verify53.py
cd "$tmp"
if [[ -f "$root/NUMERIA_V186_M45.zip" ]]; then
  echo "de9fe165f5c80650ff9994ec8a0243273f5ac5148f230cf2d8503e60a157ad09  $root/NUMERIA_V186_M45.zip" | sha256sum --quiet -c -
  python -m zipfile -e "$root/NUMERIA_V186_M45.zip" .
  prior="$tmp/NUMERIA_V186_M45"
else
  prior=$(realpath "$root/../NUMERIA_V186_M45")
fi
echo "aaaed3fbe3a465d83195c681a974aaf931e1439e0ae4aec0994b185fc8a79a67  $prior/SHA256SUMS" | sha256sum --quiet -c -
(cd "$prior" && sha256sum --quiet -c SHA256SUMS)
if [[ -f "$prior/NUMERIA_V186_M31.zip" ]]; then
  echo "bc29d1633f8ec560dfda1736c466ac4280fcd2b9a615ea1e65d9c55851aa45af  $prior/NUMERIA_V186_M31.zip" | sha256sum --quiet -c -
  python -m zipfile -e "$prior/NUMERIA_V186_M31.zip" .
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
export PYTHONPATH="$root:$prior:$base:$tmp/s37:$tmp/s41:$tmp/s42:$tmp/s43:$tmp/s44"
out=$(realpath "${1:?output directory required}")
mkdir -p "$out"
for h in 96 128; do
  for p in 0 1; do
    python -O "$root/expand_m96_m128.py" "$h" "$p" "$out/sector-$h-$p.json" > "$out/sector-$h-$p.log" 2>&1 &
    ids[$p]=$!
  done
  failed=0
  for p in 0 1; do wait "${ids[$p]}" || failed=1; done
  if (( failed )); then exit 2; fi
done
