#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
export OMP_STACKSIZE=48M
ulimit -s 65536
python3 moments.py
options="-std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math -fopenmp"
g++ $options king.cpp -o king
./king > main.log
head -1 main.log
tail -1 main.log
if [ "${1:-}" = both ]; then
 g++ $options -DRECHECK -DORDER=18 king.cpp -o king2
 ./king2 > repeat.log
 head -1 repeat.log
 tail -1 repeat.log
fi
