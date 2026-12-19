#!/usr/bin/env bash
# Verify the certificate, run the experiments and produce the figures and the quoted values.
# Every stage stops at the first failure. See README.md.
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C.UTF-8
export PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
sha256sum -c SHA256SUMS
( cd certificate; bash run.sh )
( cd observables; python3 -B shape.py > bounds.csv; sha256sum -c expected.sha256; echo 'OBSERVABLES_OK' )
( cd ladder; python3 -B experiment.py --jobs "${JOBS:-3}"; python3 -B direct.py; python3 -B verify.py; python3 -B dimensional.py )
( cd thermal; python3 -B thermal.py; python3 -B check_thermal.py )
( cd figures; python3 -B values.py; python3 -B cell.py; python3 -B figures.py )
echo 'ALL_CHECKS_PASSED'
