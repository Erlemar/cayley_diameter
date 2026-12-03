#!/bin/bash
# second batch of thin10 runs (larger credit cap); started while the first batch is still running
cd /home/and-l
run() { # name alpha threads CR CMAX WMAX LOGSIZE C0
  ( OMP_NUM_THREADS=$3 THIN9_ALPHA=$2 THIN10_STOPEMPTY=1 nohup ./thin10 $4 $5 $6 4 0 1 $7 $8 60000000 3 1 > t10/$1.out 2> t10/$1.err; echo "exit $?" >> t10/$1.out ) &
}
run a6_w11_c30 63 8 4 30 11 25 12
run a6_w12_c30 63 8 4 30 12 27 12
wait
