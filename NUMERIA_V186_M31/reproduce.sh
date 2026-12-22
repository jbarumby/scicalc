#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$root"
sha256sum -c SHA256SUMS
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
for n in 37 41 42 43 44; do
    origin="$root/$n.zip"
    if [[ ! -f "$origin" ]]; then
        origin="$root/../NUMERIA_V186S$n.zip"
        if ((n<=42)); then origin="$root/../NUMERIA_V186S$n/NUMERIA_V186S$n.zip"; fi
    fi
    cp "$origin" "$work/$n.zip"
done
cd "$work"
sha256sum -c "$root/INPUTS.sha256"
for n in 37 41 42 43 44; do python -m zipfile -e "$n.zip" "s$n"; done
export PYTHONPATH="$work/s37:$work/s41:$work/s42:$work/s43:$work/s44"
d=s44/NUMERIA_V186S44
(cd "$d" && sha256sum --quiet -c SHA256SUMS)
python -m NUMERIA_V186S44.moved_cut_refined --s37 s37 --bands "$d/FOUR_BANDS.json" --intermediate "$d/INTERMEDIATE_TAIL.json" --targets 16 24 32 --out replay.json
cmp replay.json "$d/MOVED_CUT_REFINED_PROGRESS.json"
echo 'S44 replay OK'
for mode in normal optimized; do
    opt=()
    if [[ $mode == optimized ]]; then opt=(-O); fi
    python "${opt[@]}" "$root/test_m31.py" -v
    for p in 0 1; do
        python "${opt[@]}" "$root/certify.py" "$p" "$mode-$p.json" > "$mode-$p.log" &
        ids[$p]=$!
    done
    for p in 0 1; do
        wait "${ids[$p]}"
        cmp "$mode-$p.json" "$root/result-$p.json"
        cmp "$mode-$p.log" "$root/run-$p.log"
        echo "$mode parity $p OK"
    done
done
