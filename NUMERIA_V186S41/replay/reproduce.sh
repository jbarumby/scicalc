#!/usr/bin/env bash
set -euo pipefail
base=$(cd -- "${1:?Pass the extracted S37 directory}" && pwd)
cd -- "$(dirname -- "$0")"
export PYTHONPATH="$PWD:$base${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
if [[ -f SHA256SUMS ]]; then sha256sum --quiet -c SHA256SUMS; fi
temp=$(mktemp -d)
trap 'rm -rf -- "$temp"' EXIT
d=NUMERIA_V186S41
for mode in normal optimized; do
    args=()
    if [[ $mode == optimized ]]; then args=(-O); fi
    python "${args[@]}" -m "$d.angular_audit" --out "$temp"
    python "${args[@]}" -m "$d.angular_gaunt" > "$temp/GAUNT_CLEBSCH_GORDAN.json"
    python "${args[@]}" -m "$d.physical" --s37-root "$base" --out "$temp"
    for name in SYLVESTER_CORRECTED HANKEL_ANGULAR LOEWNER_CORRECTED GAUNT_CLEBSCH_GORDAN SCHUR_CERTIFICATES CRITICAL_DIRECTIONS; do
        cmp "$temp/$name.json" "$d/$name.json"
    done
    python "${args[@]}" -m unittest -v "$d.test_angular" "$d.test_high_arch"
    printf '%s exact certificates reproduced\n' "$mode"
done
