#!/usr/bin/env bash
set -euo pipefail
base=$(cd -- "$1" && pwd)
cd -- "$(dirname -- "$0")"
export PYTHONPATH="$PWD:$base${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 S37_ROOT="$base"
if [[ -f SHA256SUMS ]]; then sha256sum --quiet -c SHA256SUMS; fi
python - "$base" "${@:2}" <<'PY'
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

p=Path('NUMERIA_V186S38')
s=sys.argv[1]
n=p.name
cases=[
    ('RESIDUAL','residual',['--s37-root',s]),
    ('COMPARISON','compare',['--s37-root',s]),
    ('ZERO_X','zero_x_control',[s+'/NUMERIA_V186S37/evidence/ANISOTROPIC.json','--out','/dev/stdout']),
]
if len(sys.argv)==5:
    receipt,raw,geometry=sys.argv[2:5]
    cases.append(('S30_BRIDGE','audit_s30_bridge',
                  ['--s30',receipt,'--raw-archive',raw,'--geometry-archive',geometry]))
elif len(sys.argv)!=2:
    raise SystemExit('Provide S37 root and optionally all three S30 archival inputs')
for opt in ([],['-O']):
    prefix=[sys.executable,*opt,'-m']
    for name,module,args in cases:
        data=subprocess.check_output([*prefix,f'{n}.{module}',*args])
        if data!=(p/f'{name}.json').read_bytes():
            raise SystemExit(f'{name} replay mismatch {opt}')
        print(f'{opt or "normal"} {name} {sha256(data).hexdigest()}',flush=True)
    subprocess.run([*prefix,'unittest','-v',f'{n}.test_s38',f'{n}.test_digamma',f'{n}.test_galerkin'],
                   check=True,stderr=sys.stdout)
PY
