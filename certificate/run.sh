#!/usr/bin/env bash
# Run the verification programs and compare their outputs with the digests of expected.sha256.
# The transcript and the tables of enclosing disks and signs are left in results/.
set -euo pipefail
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
root=$(cd -- "$(dirname -- "$0")" && pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT

(
    cd -- "$tmp"
    python3 -B "$root/stationary.py"
    python3 -B "$root/tail.py"
    python3 -B "$root/region.py"
    g++ -std=c++17 -O3 -fopenmp -Wall -Wextra -fsanitize=undefined \
        -fno-sanitize-recover=all "$root/transport.cpp" -o transport
    ./transport > rows.txt
    python3 -B "$root/winding.py"
    python3 -B "$root/signs.py"
) | tee "$tmp/checks.txt"

mkdir -p -- "$root/results"
for file in checks.txt disks_reference.csv disks_even.csv disks_odd.csv signs.csv; do
    cp -- "$tmp/$file" "$root/results/$file"
done
( cd -- "$root/results" && sha256sum -c "$root/expected.sha256" )
printf '%s\n' 'CERTIFICATE_OK'
