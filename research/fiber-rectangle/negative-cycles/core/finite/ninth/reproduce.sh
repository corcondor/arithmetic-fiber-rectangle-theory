#!/bin/sh
# From core/finite/ninth, Python 3.10 or newer and a C++17 compiler.
set -eu
unset PYTHONOPTIMIZE
export LC_ALL=C
python=${PYTHON:-python3}
cxx=${CXX:-c++}
test "${1:-}" = full || test "$#" -eq 0 || exit 2
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for job in grid rgrid harmonic orbit ising signed rtrace period static curvature borel; do
    "$python" -B "$job.py" > "$out/$job.txt"
    diff -u "$job.txt" "$out/$job.txt"
    echo "$job OK"
done
# Alternate mesh and precision, identical outward bounds on the six quantities.
sed -e 's/U, N = 128, 90/U, N = 144, 99/' -e 's/M, K = 16, 64/M, K = 32, 56/' \
    -e 's/i==15/i==30/' -e 's/2\*\*360/2**384/' orbit.py > "$out/sweep.py"
"$python" -B "$out/sweep.py" > "$out/sweep.txt"
grep -q 'certified segments 4608' "$out/sweep.txt"
tail -n 6 "$out/sweep.txt" > "$out/secondbounds"
tail -n 6 orbit.txt > "$out/firstbounds"
diff -u "$out/firstbounds" "$out/secondbounds"
echo "second mesh OK"
"$python" -B uniformizer.py "$@"
if test "${1:-}" = full; then
    "$cxx" -O3 -march=native -std=c++17 second.cpp -o "$out/second"
    "$out/second" < uniformizer.txt > "$out/second.txt"
    diff -u second.txt "$out/second.txt"
    echo "second coefficient recurrence OK"
fi
if test "${1:-}" = full; then
    "$cxx" -O3 -march=native -std=c++17 ../eighth/exact.cpp -o "$out/extra"
    "$out/extra" 14407 14407 > "$out/extra.txt"
    grep -Ex '14407 9671 9605 6479 [|][[:space:]]*' "$out/extra.txt"
    echo "extra prime 14407 OK"
fi
