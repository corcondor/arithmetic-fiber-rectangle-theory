#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for name in origin crossing moment degree affine eigen direct
do
    python3 -B "$name.py" > "$tmp"
    diff -u "$name.txt" "$tmp"
    echo "$name PASS"
done
