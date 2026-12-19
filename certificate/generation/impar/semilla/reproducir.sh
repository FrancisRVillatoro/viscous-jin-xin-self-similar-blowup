#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
privado=$(mktemp -d "$PWD/tmp.XXXXXXXXXX")
export TMPDIR="$privado"
trap 'rm -rf -- "$privado"' EXIT
python3 inicio.py "$privado/inicio.txt"
(
cd ../../semilla
g++ -std=c++17 -O3 disparo.cpp -lgmpxx -lgmp -o "$privado/disparo"
"$privado/disparo" "$privado/inicio.txt" "$privado/paso.txt" 384 80 1 4 72
"$privado/disparo" "$privado/paso.txt" "$privado/semilla.txt" 512 116 2 2 77
"$privado/disparo" "$privado/semilla.txt" "$privado/control.txt" 640 160 4 1 98
)
python3 - "$privado" <<'PY'
from decimal import Decimal as D, getcontext
from pathlib import Path
import sys
getcontext().prec=110
base=Path(sys.argv[1])
s=list(map(D,(base/'semilla.txt').read_text().split()))
t=list(map(D,(base/'control.txt').read_text().split()))
for v in [s,t]:
    if len(v)!=578 or v[0]!=0 or any(v[i:i+3]!=v[i+3:i+6] for i in range(2,len(v),6)):
        raise ValueError('Simetría de las semillas')
absmax=max(abs(x-y)for x,y in zip(s,t))
relmax=max(abs((x-y)/y)for x,y in zip(s[1:],t[1:]))
print('Cambio máximo absoluto',absmax)
print('Cambio máximo relativo sin a = 0',format(relmax,'.12e'))
if absmax>=D('1e-72') or relmax>=D('1e-72'):
    raise ValueError('Comprobar el refinamiento de la semilla')
PY
cp "$privado/semilla.txt" semilla.txt
echo SEMILLA_IMPAR_OK
