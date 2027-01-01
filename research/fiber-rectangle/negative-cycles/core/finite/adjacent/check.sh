#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for f in steps separation repair reflection reflection_content alloffset adjacent7 edges joint; do
    python3 -B "$f.py" > "$tmp"
    diff -u "$f.txt" "$tmp"
    printf 'PASS %s\n' "$f"
done
