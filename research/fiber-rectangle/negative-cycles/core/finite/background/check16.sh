#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ "${1:-}" != quick ]; then
    g++ -std=c++17 -O3 -fopenmp contract16.cpp -lgmpxx -lgmp -o "$tmp/fold"
    export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
fi
for n in 32768 32769; do
    suffix=''
    if [ "$n" = 32768 ]; then suffix='_even'; fi
    if [ "${1:-}" != quick ]; then
        "$tmp/fold" 16 "$n" 18 > "$tmp/coef"
        diff -u "coefficients$suffix.txt" "$tmp/coef"
        m=$((10-n%2))
        "$tmp/fold" 4 "$m" 4 > "$tmp/test"
        python3 -B verify16.py "$n" "$tmp/test" > "$tmp/out"
        echo "N=$n degree 36 and N=$m subset comparison PASS"
    else
        python3 -B verify16.py "$n" > "$tmp/out"
    fi
    diff -u "result16$suffix.txt" "$tmp/out"
    echo "N=$n rational enclosures PASS"
done
