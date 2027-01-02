#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
export OPENBLAS_NUM_THREADS=1
mode=${1:-full}
case "$mode" in quick|full) ;; *) echo "use sh reproduce.sh [quick|full]" >&2; exit 2;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
run_py(){
    key="$1"
    shift
    python3 -B "$key.py" "$@" > "$tmp/$key"
    diff -u "$key.txt" "$tmp/$key"
    echo "$key checked"
}
run_cpp(){
    "${CXX:-c++}" -std=c++17 -O3 -march=native "$1.cpp" -lgmpxx -lgmp -o "$tmp/$1"
    "$tmp/$1" > "$tmp/$1.out"
    diff -u "$1.txt" "$tmp/$1.out"
    echo "$1 checked"
}
if [ "$mode" = full ]; then
    run_cpp extended
    run_cpp cartier
    run_py capacity full
    run_py digit17
else
    run_py capacity
fi
run_py spectrum
run_py edge
run_py transverse
run_py example
