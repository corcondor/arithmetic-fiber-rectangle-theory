#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for name in centered scalar polar odd_words dyadic_window/check; do
  python3 -B "$name.py" > "$out/log"
  diff -u "$name.txt" "$out/log"
  printf 'PASS %s\n' "$name"
done
if [ "$#" -gt 0 ] && [ "$1" = "--regenerate" ]; then
  c++ -std=c++17 -O3 dyadic_window/jet.cpp -o "$out/jet"
  "$out/jet" > "$out/samples.txt"
  diff -u dyadic_window/samples.txt "$out/samples.txt"
  printf 'PASS regenerated 140 samples\n'
fi
