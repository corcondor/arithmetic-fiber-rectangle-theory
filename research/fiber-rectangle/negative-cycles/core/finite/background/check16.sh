#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ "${1:-}" != quick ]; then
    g++ -std=c++17 -O3 -fopenmp contract16.cpp -lgmpxx -lgmp -o "$tmp/fold"
    export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
    "$tmp/fold" 16 32769 18 > "$tmp/coef"
    diff -u coefficients.txt "$tmp/coef"
    echo 'degree 36: integer coefficients PASS'
fi
python3 -B verify16.py > "$tmp/out"
diff -u result16.txt "$tmp/out"
echo 'rational enclosures PASS'
