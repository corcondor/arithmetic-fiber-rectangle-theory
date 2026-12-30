#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 CXX="${CXX:-c++}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
mode=${1:-exact}
case "$mode" in quick|exact|full) ;; *) echo 'usage: sh reproduce.sh [quick|exact|full]' >&2; exit 2;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
check() {
    key=$1
    shift
    "$@" >"$tmp/$key"
    diff -u "$key.txt" "$tmp/$key"
    echo "$key checked"
}
for k in characters fields41 branch41 fourier41; do check "$k" python3 -B "$k.py"; done
if [ "$mode" = quick ]; then check verify python3 -B verify.py; exit 0; fi
check sampling python3 -B sampling.py
"$CXX" -std=c++17 -march=native -O3 nineteen.cpp -lgmpxx -lgmp -o "$tmp/n19"
check nineteen "$tmp/n19"
check verify python3 -B verify.py "$mode"
if [ "$mode" = full ]; then check fourier41full python3 -B fourier41.py full; fi
