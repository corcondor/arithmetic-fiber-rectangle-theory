#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for f in tilt tower wells copies rays; do
    python3 -B "$f.py" > "$tmp/$f"
    diff -u "$f.txt" "$tmp/$f"
    echo "$f PASS"
done
case "${1:-full}" in
quick) sh check16.sh quick ;;
full)
    sh check_power.sh
    sh check16.sh
    python3 -B first.py 500 > "$tmp/first"
    diff -u slope500.txt "$tmp/first"
    echo '500 digits PASS' ;;
*) echo "usage: sh check.sh [quick|full]" >&2; exit 1 ;;
esac
