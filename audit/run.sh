#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6}
export OMP_STACKSIZE=48M
ulimit -s 65536
python3 tables.py
sh setup.sh
case "${1:-basic}" in
  basic) sh basic.sh;;
  avx) sh build.sh;;
  *) exit 2;;
esac
./verify > check.log
head -1 check.log
tail -1 check.log
python3 fault_test.py > tests.log
cat tests.log
