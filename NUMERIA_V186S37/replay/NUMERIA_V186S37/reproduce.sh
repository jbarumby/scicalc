#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname -- "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python_bin=${1:-python}
optional_s27c_zip=${2:-}
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
s=NUMERIA_V186S37
prepared=NUMERIA_V186S32/sources/v97-prepared.zip
beta=NUMERIA_V186S31/evidence/beta-v129.json
if [[ -f SHA256SUMS ]]; then sha256sum --quiet -c SHA256SUMS; fi
"$python_bin" -c 'import sys,flint; print(sys.version); print("python-flint",flint.__version__)'
for mode in normal optimized; do
    opts=()
    if [[ $mode == optimized ]]; then opts=(-O); fi
    run() { "$python_bin" "${opts[@]}" -m "$@"; }
    time run "$s.physical_probes" --prepared "$prepared" --out "$tmp/PHYSICAL_PROBES.json"
    time run "$s.scalar_schur" --prepared "$prepared" --out "$tmp/SCALAR_SCHUR.json"
    time run "$s.weighted_probes" --prepared "$prepared" --out "$tmp/WEIGHTED_PROBES.json"
    time run "$s.weighted_probes" --prepared "$prepared" --head-probe-count 8 --out "$tmp/PROGRESSION.json"
    time run "$s.weighted_probes" --prepared "$prepared" --head-probe-count 8 --tail-probe-rows 512 --out "$tmp/PROGRESSION_512_ROWS.json"
    time run "$s.weighted_probes" --prepared "$prepared" --head-probe-count 8 --tail-probe-rows 1024 --weighted-frequency 2500 --out "$tmp/ANISOTROPIC.json"
    time run "$s.pilot_congruence" "$tmp/WEIGHTED_PROBES.json" --out "$tmp/CONGRUENCE.json"
    time run "$s.extended_congruence" "$tmp/ANISOTROPIC.json" --out "$tmp/EXTENDED_CONGRUENCE.json"
    time run "$s.failure_diagnostic" "$tmp/ANISOTROPIC.json" --out "$tmp/NEXT_PREFIX.json"
    time run "$s.weighted_pilot" --bundle "$PWD" --out "$tmp/WEIGHTED_FREQUENCY.json"
    time run "$s.history_audit" --beta "$beta" > "$tmp/HISTORY_PORTABLE.json"
    if [[ -n $optional_s27c_zip ]]; then
        time run "$s.history_audit" --beta "$beta" --raw-zip "$optional_s27c_zip" > "$tmp/HISTORY_AUDIT.json"
        cmp "$s/evidence/HISTORY_AUDIT.json" "$tmp/HISTORY_AUDIT.json"
        printf 'Original S27C raw archive and its four pinned members verified in %s mode\n' "$mode"
    fi
    for name in PHYSICAL_PROBES SCALAR_SCHUR WEIGHTED_PROBES PROGRESSION PROGRESSION_512_ROWS ANISOTROPIC CONGRUENCE EXTENDED_CONGRUENCE NEXT_PREFIX WEIGHTED_FREQUENCY HISTORY_PORTABLE; do
        cmp "$s/evidence/$name.json" "$tmp/$name.json"
        printf '%s exact replay passed in %s mode\n' "$name" "$mode"
    done
    for bits in 192 256; do
        fixture=PARITY_WEIGHT_CONTROL
        if [[ $bits == 256 ]]; then fixture=PARITY_WEIGHT_CONTROL_256; fi
        run AUDIT_REPLAY_FULL.parity_weight_control AUDIT_REPLAY_FULL/results/SPATIAL.json --bits "$bits" > "$tmp/$fixture.json"
        cmp "AUDIT_REPLAY_FULL/results/$fixture.json" "$tmp/$fixture.json"
    done
    run unittest -v NUMERIA_V186S37.test_s37
done
