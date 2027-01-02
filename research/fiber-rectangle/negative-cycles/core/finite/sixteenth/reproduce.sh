#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
case "${1:-full}" in quick|full) ;; *) echo "use sh reproduce.sh [quick|full]" >&2; exit 2;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for key in norms orbit lift16 scales split eleven16 structural slopes41 digits41 boundary41; do
    if [ "${1:-full}" = quick ] && [ "$key" = boundary41 ]; then continue; fi
    python3 -B "$key.py" > "$tmp/$key"
    diff -u "$key.txt" "$tmp/$key"
    echo "$key checked"
done
