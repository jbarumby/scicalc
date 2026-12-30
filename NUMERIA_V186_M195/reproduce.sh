#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
runtime="${PYTHON:-python3.12}"
"$runtime" -O verify.py
exec "$runtime" replay195.py --compare "$@"
