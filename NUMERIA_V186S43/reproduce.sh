#!/usr/bin/env bash
set -euo pipefail
package=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ $# -lt 7 || $# -gt 8 ]]; then
    echo "Uso: $0 S27C.zip S32_REPLAY_FULL.zip S37.zip S38.zip S41.zip S42.zip J3600.zip [diretorio-de-replay]" >&2
    exit 2
fi
archives=()
for f in "${@:1:7}"; do
    archives+=("$(realpath -- "$f")")
done
if [[ $# == 8 ]]; then
    mkdir -p -- "$8"
    output=$(realpath -- "$8")
else
    output=$(mktemp -d)
fi
(
    cd "$package"
    sha256sum --quiet -c SHA256SUMS
)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$(dirname -- "$package"):$output/s37:$output/s41:$output/s42${PYTHONPATH:+:$PYTHONPATH}"
python "$package/bridge_audit.py" --s27c "${archives[0]}" --s32 "${archives[1]}" \
    --s37 "${archives[2]}" --s38 "${archives[3]}" --s41 "${archives[4]}" \
    --s42 "${archives[5]}" --j3600 "${archives[6]}" > "$output/HISTORICAL_BRIDGE.json"
cmp "$output/HISTORICAL_BRIDGE.json" "$package/HISTORICAL_BRIDGE.json"
python -m zipfile -e "${archives[2]}" "$output/s37"
python -m zipfile -e "${archives[4]}" "$output/s41"
python -m zipfile -e "${archives[5]}" "$output/s42"
for mode in normal optimized; do
    options=()
    if [[ "$mode" == optimized ]]; then
        options=(-O)
    fi
    python "${options[@]}" -m unittest discover -s "$package" -p 'test_*.py'
    mkdir -p "$output/$mode"
    python "${options[@]}" "$package/defect.py" --s37-root "$output/s37" > "$output/$mode/RANK_ONE_DEFECT.json"
    python "${options[@]}" "$package/arithmetic.py" --out-dir "$output/$mode"
    for name in RANK_ONE_DEFECT ANGULAR_COUPLING ARITHMETIC_DISPLACEMENT; do
        cmp "$output/$mode/$name.json" "$package/$name.json"
    done
done
python -m NUMERIA_V186S43.physical --s37 "$output/s37" --s41 "$output/s41" --s42 "$output/s42" \
    --out "$output/GATE.json"
cmp "$output/GATE.json" "$package/GATE.json"
python -m NUMERIA_V186S43.physical --s37 "$output/s37" --s41 "$output/s41" --s42 "$output/s42" \
    --gate-file "$output/GATE.json" --targets 40 48 64 --bits 1536 --out "$output/BLOCK_SCHUR.json"
cmp "$output/BLOCK_SCHUR.json" "$package/BLOCK_SCHUR.json"
for name in RANK_ONE_DEFECT ANGULAR_COUPLING ARITHMETIC_DISPLACEMENT; do
    cp "$output/normal/$name.json" "$output/$name.json"
done
python "$package/collect.py" "$output" "$output"
cmp "$output/RESULTS.json" "$package/RESULTS.json"
cmp "$output/CRITICAL_DIRECTIONS.json" "$package/CRITICAL_DIRECTIONS.json"
printf 'Reprodução concluída em %s\n' "$output"
