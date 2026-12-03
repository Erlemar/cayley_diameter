#!/bin/bash
# launches the first batch of thin10 runs on the rented machine; the machine shuts down when all have ended
cd ~
g++ -O2 -fopenmp -o thin10 thin10.cpp || exit 1
mkdir -p t10
run() { # name alpha threads CR CMAX WMAX LOGSIZE C0
  ( OMP_NUM_THREADS=$3 THIN9_ALPHA=$2 THIN10_STOPEMPTY=1 nohup ./thin10 $4 $5 $6 4 0 1 $7 $8 60000000 3 1 > t10/$1.out 2> t10/$1.err; echo "exit $?" >> t10/$1.out ) &
}
run a6_w12_c18 63 8 4 18 12 27 12
run a5_w12_c18 31 8 4 18 12 27 12
run a6_w13_c12 63 8 4 12 13 29 12
run a5_w13_c12 31 8 4 12 13 29 12
wait
sudo shutdown -h now
