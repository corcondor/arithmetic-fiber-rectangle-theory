#!/bin/sh
# From a checkout containing finite/{fourth,...,twelfth}. Do not disable assertions.
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
case "$#" in 0) mode=exact ;; 1) mode=$1 ;; *) exit 2 ;; esac
case "$mode" in quick|exact|full) ;; *) echo 'Use quick, exact or full' >&2; exit 2 ;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
    name=$1
    shift
    "$CXX" -O3 -std=c++17 "$name.cpp" -o "$tmp/$name" "$@"
}
check() {
    key=$1
    shift
    "$@" >"$tmp/$key.out"
    diff -u "$key.txt" "$tmp/$key.out"
    echo "$key checked"
}
export CXX="${CXX:-c++}"
for name in residues anchors; do
    check "$name" python3 -B "$name.py"
done
if [ "$mode" = full ]; then
    compile root -lgmpxx -lgmp
    check root "$tmp/root" 512
    check parity python3 -B parity.py full
    python3 -B minus.py --long >"$tmp/minus.long"
    tail -n "$(wc -l <minus.txt)" "$tmp/minus.long" >"$tmp/minus.tail"
    diff -u minus.txt "$tmp/minus.tail"
    echo 'minus including resultant check passed'
else
    check parity python3 -B parity.py
    check minus python3 -B minus.py
fi
if [ "$mode" = quick ]; then
    echo 'Short run using the saved root, prime tables, nodes and algebraic equations'
    exit 0
fi
compile states
check states "$tmp/states"
if [ "$mode" = exact ]; then
    compile root -lgmpxx -lgmp
    "$tmp/root" 64 >"$tmp/root.short"
    head -n 7 root.txt >"$tmp/root.ref"
    diff -u "$tmp/root.ref" "$tmp/root.short"
    echo 'root through 64 base-11 digits checked'
fi
for name in plus arch cm root_crt cofactor; do
    check "$name" python3 -B "$name.py"
done
echo "All checks for mode $mode passed"
