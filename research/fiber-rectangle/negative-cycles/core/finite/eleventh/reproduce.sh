#!/bin/sh
# Python 3.10+ with assertions. The "full" mode additionally requires C++17 and GMP.
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
case "$#" in 0) mode=exact ;; 1) mode=$1 ;; *) exit 2 ;; esac
case "$mode" in exact|quick|full|numeric) ;; *) echo 'Use exact, quick, full, or numeric' >&2; exit 2 ;; esac
if [ "$mode" = numeric ]; then
    exec python3 -B theta.py
fi
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for name in jets layers exception sieve all11; do
    if [ "$mode" = quick ] && [ "$name" = all11 ]; then
        echo 'Skipped long all11 resultant certificate'
        continue
    fi
    if [ "$name" = sieve ] && [ "$mode" = full ]; then
        python3 -B sieve.py full > "$tmp"
    else
        python3 -B "$name.py" > "$tmp"
    fi
    diff -u "$name.txt" "$tmp"
    echo "$name checked"
done
