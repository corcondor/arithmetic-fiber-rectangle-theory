#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in cubic diagonal wind seven poles graph7; do
    python3 -B "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
    echo "$name passed"
done
