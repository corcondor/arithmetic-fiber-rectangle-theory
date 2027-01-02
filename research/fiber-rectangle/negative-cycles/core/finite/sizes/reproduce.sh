#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Pure Python 3.10+, assertions required.
for name in even counts certify evenlevels larger paths
do
    python3 -B "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
    echo "$name PASS"
done
# Rebuild the ten-row output, including compiled versions of the small tests.
g++ -std=c++17 -O3 large.cpp -o "$tmp/calc"
"$tmp/calc" > "$tmp/large.txt"
diff -u large.txt "$tmp/large.txt"
echo 'large PASS'
