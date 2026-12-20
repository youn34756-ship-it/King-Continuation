#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p trials
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
export OMP_STACKSIZE=48M
ulimit -s 65536
(cd original && python3 moments.py)
g++ -std=c++17 -march=native -O3 -fopenmp -ffp-contract=off trials.cpp -o trials.bin
./trials.bin
