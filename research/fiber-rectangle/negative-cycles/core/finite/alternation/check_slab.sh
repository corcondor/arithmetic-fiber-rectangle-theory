#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 slab.cpp -lgmpxx -lgmp -o "$tmp/slab"
for row in '6 12 512 112' '8 16 512 128' '10 18 512 128' '12 22 2048 144' '14 26 8192 156'
do
    set -- $row
    "$tmp/slab" "$@" > "$tmp/$1"
done
python3 -B slab.py "$tmp/6" "$tmp/8" "$tmp/10" "$tmp/12" "$tmp/14" > "$tmp/c"
diff -u slab.txt "$tmp/c"
echo '5 uniform bounds, both parities PASS'
