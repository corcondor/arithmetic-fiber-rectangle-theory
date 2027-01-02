#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for x in tail elliptic
do
    python3 -B "$x.py" > "$tmp/$x"
    diff -u "$x.txt" "$tmp/$x"
    echo "$x PASS"
done
sh check_contract.sh
sh check_slab.sh
