#!/bin/sh
# Run in this directory with Python 3.10 or later. No external packages.
set -eu
unset PYTHONOPTIMIZE
export LC_ALL=C
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for job in marks bridge seed marked; do
    "${PYTHON:-python3}" -B "$job.py" > "$out/$job.txt"
    diff -u "$job.txt" "$out/$job.txt"
    echo "$job OK"
done
