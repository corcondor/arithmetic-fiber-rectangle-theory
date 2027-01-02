#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for f in dyadic_mark odd_disk weighted3 tern1 tern02 ray checkscalar weighted7 zoom companion7; do
    case "$f" in
        companion7) python3 -B "$f.py" 3 > "$tmp";;
        *) python3 -B "$f.py" > "$tmp";;
    esac
    diff -u "$f.txt" "$tmp"
    printf 'PASS %s\n' "$f"
done
