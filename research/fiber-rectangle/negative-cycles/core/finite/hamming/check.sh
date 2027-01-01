#!/bin/sh
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
for file in hamming_check response residue rays fold/fold52
do
    python3 -B "$file.py" > "$d/result"
    diff -u "$file.txt" "$d/result"
    printf 'PASS %s\n' "$file"
done
