#!/bin/sh
# From this directory. The "full" option regenerates the new prime table.
set -eu
export LC_ALL=C
cxx=${CXX:-c++}
python=${PYTHON:-python3}
test "${1:-}" = full || test "$#" -eq 0 || exit 2
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
check_log() {
    diff -u "$1.txt" "$out/$1.txt"
    echo "$1 OK"
}
if test "${1:-}" = full; then
    "$cxx" -O3 -std=c++17 -march=native spectrum.cpp -o "$out/spectrum"
    "$out/spectrum" 2501 5000 > "$out/primes.txt"
    check_log primes
    sed 's/2500/5000/g' ../sixth/spectrum.cpp > "$out/original.cpp"
    "$cxx" -O3 -std=c++17 -march=native "$out/original.cpp" -o "$out/original"
    for p in 2609 3469 4931 4999; do
        "$out/original" "$p" "$p"
    done > "$out/scalar.txt"
    check_log scalar
fi
grep -E '^(2609|3469|4931|4999) ' primes.txt > "$out/scalar.txt"
check_log scalar
for job in moments quadratic deformation five seven eleven local; do
    "$python" -B "$job.py" > "$out/$job.txt"
    check_log "$job"
done
"$cxx" -O3 -std=c++17 scan.cpp -o "$out/scan"
"$python" -B bound.py "$out/scan" > "$out/bound.txt"
check_log bound
