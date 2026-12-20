#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -mavx512f -std=c++17 -ffp-contract=off -fno-fast-math -fopenmp verify.cpp -o verify
