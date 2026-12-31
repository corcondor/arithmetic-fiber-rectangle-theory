#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 contract.cpp -lgmpxx -lgmp -o "$tmp/contract"
python3 -B scan.py "$tmp/contract" > "$tmp/s"
diff -u scan.txt "$tmp/s"
echo '864 rows PASS'
if [ "$#" -ne 0 ] && [ "$1" = scan ]; then exit 0; fi
for hn in '10 513' '12 2048' '12 2049' '12 4097' '12 8194' '12 8195' '14 8192' '14 8193'
do
    set -- $hn
    "$tmp/contract" "$1" "$2" 15 > "$tmp/$2"
done
python3 -B contract.py "$tmp/513" "$tmp/2048" "$tmp/2049" "$tmp/4097" "$tmp/8194" "$tmp/8195" "$tmp/8192" "$tmp/8193" > "$tmp/c"
diff -u contract.txt "$tmp/c"
echo '8 large rows PASS'
