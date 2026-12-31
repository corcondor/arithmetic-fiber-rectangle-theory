#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for r in 0 9; do
    g++ -std=c++17 -O3 -DDEPTH=$r mom.cpp -lgmpxx -lgmp -o "$tmp/m$r"
done
"$tmp/m0" 32 127 20 0 > "$tmp/e6"
"$tmp/m0" 128 511 24 0 > "$tmp/e8"
"$tmp/m9" 512 512 26 148 > "$tmp/e10"
"$tmp/m9" 2048 2048 30 160 > "$tmp/e12"
python3 -B power.py "$tmp/e6" "$tmp/e8" "$tmp/e10" "$tmp/e12" > "$tmp/out"
diff -u power.txt "$tmp/out"
echo 'Uniform comparison PASS'
