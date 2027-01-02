#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unset PYTHONOPTIMIZE
for f in check depth3 spectrum trees period rect_theory/reconstruct rect_phys/weighted rect_pad/rectangle order/audit rows/proof rows/examples rows/carry marked/audit specialization/return elliptic/bridge elliptic/sharp specialization/test rows/odd elliptic/jdigits rows/odd_extension specialization/sublinear specialization/inequalities elliptic/joint elliptic/recovery
do
    python3 -B "$f.py" | diff -u "$f.txt" -
    echo "$f verified"
done
for f in box flow
do
    g++ -std=c++17 -O3 -Wall -Wextra "specialization/$f.cpp" -o "$tmp/$f"
    "$tmp/$f" | diff -u "specialization/$f.txt" -
    echo "specialization/$f verified"
done
g++ -std=c++17 -O3 -Wall -Wextra specialization/finite.cpp -lgmpxx -lgmp -o "$tmp/finite"
"$tmp/finite" | diff -u specialization/finite.txt -
echo "specialization/finite verified"
