#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=${1:-replay}
mkdir -p "$out"
build=$(mktemp -d)
trap 'rm -f "$build/su2" "$build/su2fine"; rmdir "$build"' EXIT
g++ -O3 -std=c++17 -fopenmp -march=native -DOUTPUT_HZ=128 su2.cpp -o "$build/su2fine"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-9}"
"$build/su2fine" 8 2048 16 128 72 30261230 > "$out"/8-2048-fine.tsv.tmp
mv "$out"/8-2048-fine.tsv.tmp "$out"/8-2048-fine.tsv
"$build/su2fine" 8 4096 16 128 36 31261230 > "$out"/8-4096-refine.tsv.tmp
mv "$out"/8-4096-refine.tsv.tmp "$out"/8-4096-refine.tsv
