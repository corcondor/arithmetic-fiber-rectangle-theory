#!/bin/sh
# Run in the checkout with the preceding research notes and their tables.
set -eu
cd "$(dirname "$0")"
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" CXX="${CXX:-c++}"
case "$#" in 0) mode=exact ;; 1) mode=$1 ;; *) exit 2 ;; esac
case "$mode" in quick|exact|full) ;; *) echo 'Use quick, exact or full' >&2; exit 2 ;; esac
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
check() {
    key=$1
    shift
    "$@" >"$tmp/$key.out"
    diff -u "$key.txt" "$tmp/$key.out"
    echo "$key checked"
}
for name in horizontal curvature scan upgrade powers precision minus13 trace cmroot reductions; do
    case "$mode:$name" in
        full:scan|full:minus13) check "$name" python3 -B "$name.py" full ;;
        quick:trace|quick:cmroot|quick:reductions) continue ;;
        *) check "$name" python3 -B "$name.py" ;;
    esac
done
if [ "$mode" != quick ]; then
    for name in resonance slopes; do
        "$CXX" -O3 -std=c++17 -march=native "$name.cpp" -o "$tmp/$name"
    done
    check resonance "$tmp/resonance"
    awk '/^[0-9]/' "$tmp/resonance.out" >"$tmp/rows"
    check slopes "$tmp/slopes" <"$tmp/rows"
fi
echo "All checks for mode $mode passed"
