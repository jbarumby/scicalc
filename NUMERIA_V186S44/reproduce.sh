#!/usr/bin/env bash
set -euo pipefail
pkg=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# -lt 5 || $# -gt 6 ]]; then
    printf '%s\n' "Uso: $0 S37.zip S41.zip S42.zip S43.zip pasta [--only-tests]" >&2
    exit 2
fi
mkdir -p "$5"
dest=$(realpath -- "$5")
(cd "$pkg" && sha256sum --quiet -c SHA256SUMS)
archives=(
  a083b0aa7712dd3849b4b20d53207a5f6ea23774a33838700ba2298ab72faa49
  6daffd7da277e4c3fd194395edfe107ac128e263345ae5dbe342b1e3a3396115
  ac58b24b05f2ea7b6f4ab975228a2a5357c6936704161558352778862c007852
  980b8a9f9c4cda59fdd949c45afbfba01e8ced687479248c8b38748bb6df5a68
)
name=(s37 s41 s42 s43)
files=("$@")
for i in 0 1 2 3; do
    path=$(realpath -- "${files[i]}")
    printf '%s  %s\n' "${archives[i]}" "$path" | sha256sum --quiet -c -
    python -m zipfile -e "$path" "$dest/${name[i]}"
done
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$(dirname -- "$pkg"):$dest/s37:$dest/s41:$dest/s42:$dest/s43${PYTHONPATH:+:$PYTHONPATH}"
for mode in normal optimized; do
    opts=()
    [[ "$mode" != optimized ]] || opts=(-O)
    python "${opts[@]}" -m unittest discover -s "$pkg" -t "$(dirname -- "$pkg")" -p 'test_*.py'
    python "${opts[@]}" -m NUMERIA_V186S44.intermediate_tail --s37 "$dest/s37" --out "$dest/INTERMEDIATE_TAIL-$mode.json"
    cmp "$dest/INTERMEDIATE_TAIL-$mode.json" "$pkg/INTERMEDIATE_TAIL.json"
    python "${opts[@]}" -m NUMERIA_V186S44.four_bands "$pkg/INTERMEDIATE_TAIL.json" "$dest/FOUR_BANDS-$mode.json"
    cmp "$dest/FOUR_BANDS-$mode.json" "$pkg/FOUR_BANDS.json"
    python "${opts[@]}" -m NUMERIA_V186S44.tight_tail --s37 "$dest/s37" --out "$dest/TIGHT_TAIL-$mode.json"
    cmp "$dest/TIGHT_TAIL-$mode.json" "$pkg/TIGHT_TAIL.json"
done
if [[ "${6:-}" == --only-tests ]]; then
    exit 0
elif [[ $# == 6 ]]; then
    exit 2
fi
args=(--s37 "$dest/s37" --s41 "$dest/s41" --s42 "$dest/s42" --s43 "$dest/s43/NUMERIA_V186S43" --out "$dest/results")
for p in 0 1; do
    run="result-160-$p.json"
    expected="$pkg/certificates/$run"
    pin=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["checkpoint_sha256"])' "$expected")
    matrix="$dest/results/matrix-160-$p.json.gz"
    if [[ ! -e "$matrix" ]]; then
        python -m NUMERIA_V186S44.certify "${args[@]}" --parity "$p"
        cmp "$dest/results/$run" "$expected"
    fi
    python -O -m NUMERIA_V186S44.certify "${args[@]}" --parity "$p" --resume-pin "$pin"
    cmp "$dest/results/$run" "$expected"
done

moved=(--s37 "$dest/s37" --bands "$pkg/FOUR_BANDS.json" --intermediate "$pkg/INTERMEDIATE_TAIL.json")
python -m NUMERIA_V186S44.moved_cut "${moved[@]}" --out "$dest/MOVED_CUT.json"
cmp "$dest/MOVED_CUT.json" "$pkg/MOVED_CUT.json"
python -O -m NUMERIA_V186S44.moved_cut_refined "${moved[@]}" --out "$dest/MOVED_CUT_REFINED.json"
cmp "$dest/MOVED_CUT_REFINED.json" "$pkg/MOVED_CUT_REFINED.json"
python -m NUMERIA_V186S44.moved_cut_refined "${moved[@]}" --targets 16 24 32 --out "$dest/MOVED_CUT_REFINED_PROGRESS.json"
cmp "$dest/MOVED_CUT_REFINED_PROGRESS.json" "$pkg/MOVED_CUT_REFINED_PROGRESS.json"
