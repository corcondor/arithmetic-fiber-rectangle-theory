#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT
for f in orbit integer_disk zero_path action progressive real_axis real_ray tail_coefficients identities; do
    python3 -B "$f.py" > "$tmpdir/$f.txt"
    diff -u "$f.txt" "$tmpdir/$f.txt"
    echo "$f passed"
done
