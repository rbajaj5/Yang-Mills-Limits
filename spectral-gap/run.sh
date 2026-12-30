#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=${1:-replay}
mkdir -p "$out"
build=$(mktemp -d)
trap 'rm -f "$build/su2" "$build/su2fine"; rmdir "$build"' EXIT
g++ -O3 -std=c++17 -fopenmp -march=native -Wall su2.cpp -o "$build/su2"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-9}"
for pair in 4-128 4-256 4-512 6-512 8-512 6-1024 8-1024 4-1024 6-2048 8-2048; do
    m=${pair%-*}
    d=${pair#*-}
    echo "$pair" >&2
    "$build/su2" "$m" "$d" 12 96 36 "$((20261230 + 1000000*m + 100*d))" > "$out/$pair.tsv.tmp"
    mv "$out/$pair.tsv.tmp" "$out/$pair.tsv"
done
