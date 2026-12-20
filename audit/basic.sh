#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -msse2 -DSSE_ONLY -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math -fopenmp verify.cpp -o verify
