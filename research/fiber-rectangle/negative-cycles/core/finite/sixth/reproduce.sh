#!/bin/sh
# From this directory. Set CXX and PYTHON to override the compiler/interpreter.
set -eu
export LC_ALL=C
cxx=${CXX:-c++}
python=${PYTHON:-python3}
test "${1:-}" = full || test "$#" -eq 0 || exit 2
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
compare() {
    diff -u "$1.txt" "$out/$1.txt"
    echo "$1 OK"
}
if test "${1:-}" = full; then
    for job in spectrum lead xcheck; do
        "$cxx" -O3 -std=c++17 "$job.cpp" -o "$out/$job"
        "$out/$job" > "$out/$job.txt"
        compare "$job"
    done
fi
"$cxx" -O3 -std=c++17 scan.cpp -o "$out/scan"
for job in stats bound band middle outer scales unit ternary lift minus constant; do
    if test "$job" = bound; then
        "$python" -B bound.py "$out/scan" > "$out/bound.txt"
    else
        "$python" -B "$job.py" > "$out/$job.txt"
    fi
    compare "$job"
done
