#!/bin/sh
# Run in eighth/. Do not disable assertions in Python or C++.
set -eu
export LC_ALL=C
unset PYTHONOPTIMIZE
cxx=${CXX:-c++}
python=${PYTHON:-python3}
test "${1:-}" = full || test "$#" -eq 0 || exit 2
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
check_log() {
    diff -u "$1.txt" "$out/$1.txt"
    echo "$1 OK"
}
"$cxx" -O3 -std=c++17 groups.cpp -o "$out/groups" -lgmpxx -lgmp
"$cxx" -O3 -std=c++17 digits.cpp -o "$out/digits" -lgmpxx -lgmp
"$out/digits" 179 150 16 > "$out/first"
head -n 1 digits.txt > "$out/ref"
diff -u "$out/ref" "$out/first"
for job in check_digits count rate pairs joint thirteen; do
    "$python" -B "$job.py" > "$out/$job.txt"
    check_log "$job"
done
"$python" -B bounds.py "$out/groups" > "$out/bounds.txt"
check_log bounds
if test "${1:-}" = full; then
    "$cxx" -O3 -std=c++17 -march=native exact.cpp -o "$out/exact"
    "$out/exact" 5001 10000 > "$out/primes.txt"
    check_log primes
    while read -r p r b ignored; do
        "$out/digits" "$p" "$r" "$b"
    done < digits.txt > "$out/digits.txt"
    check_log digits
    "$cxx" -O3 -std=c++17 -march=native baseline.cpp -o "$out/baseline"
    for p in 23 179 4999 5279 5281; do
        "$out/exact" "$p" "$p"
    done > "$out/second"
    for p in 6947 8231 9001 9973; do
        "$out/baseline" "$p" "$p"
    done >> "$out/second"
    cat ../sixth/spectrum.txt ../seventh/primes.txt primes.txt |
        grep -E '^(23|179|4999|5279|5281|6947|8231|9001|9973) ' > "$out/reference"
    diff -u "$out/reference" "$out/second"
    "$out/baseline" 5001 5500 > "$out/first56"
    head -n 56 primes.txt > "$out/reference"
    diff -u "$out/reference" "$out/first56"
    echo "two recurrences OK"
fi
