#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 CXX="${CXX:-c++}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
mode=${1:-exact}
case "$mode" in quick|exact|full) ;; *) echo 'usage: sh reproduce.sh [quick|exact|full]' >&2; exit 2;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
check() {
    key=$1
    shift
    "$@" >"$tmp/$key"
    diff -u "$key.txt" "$tmp/$key"
    echo "$key checked"
}
for k in genus41 orbit41 norm41 selector minimum rank pullback pencils; do
    check "$k" python3 -B "$k.py"
done
if [ "$mode" = quick ]; then
    python3 -B audit.py quick
    check range15 python3 -B range15.py
    exit 0
fi
python3 -B audit.py
check sparse python3 -B sparse.py
if [ "$mode" = full ]; then
    check range15 python3 -B range15.py full
    "$CXX" -O3 -std=c++17 value.cpp -lgmpxx -lgmp -o "$tmp/lift"
    while read -r d q z; do
        "$tmp/lift" "$d" "$q"
    done <samples.txt >"$tmp/samples"
    diff -u samples.txt "$tmp/samples"
    echo 'samples checked'
else
    check range15 python3 -B range15.py direct
fi
check integer python3 -B integer.py
check tail768 python3 -B tail768.py
