#!/bin/bash
# profauto10 on w4dfc: regression (PROF_CROSS=2), front audit (PROF_FRONTSAFE=1), words with overtaking pairs (PROF_CROSS=1)
H=/home/and-l; D=$H/x10; mkdir -p $D; LOG=$D/x10.log
sudo shutdown -h +2400 > /dev/null 2>&1
g++ -O2 -fopenmp -o $H/profauto10 $H/profauto10.cpp 2> $D/build.err || { echo "build failed" >> $LOG; exit 1; }
echo "started $(date -u)" >> $LOG
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1"
S="PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { TAG=$1; TH=$2; ZONE=$3; shift; shift; shift
  env "$@" PROF_DUMP=$D/dump_$TAG.txt OMP_NUM_THREADS=$TH timeout 30h $H/profauto10 $ZONE 10 4 30 4 12000000 1 > $D/$TAG.out 2>&1
  echo "$TAG: $(grep 'verification\|RESULT' $D/$TAG.out | tail -2 | tr '\n' ' ' | cut -c1-330) $(date -u)" >> $LOG; }
# 1. regression: the machinery without new words must reproduce the old engine
( run reg22_c0 6 14 $B $S PROF_ALPHA=22; run reg54_c0 6 14 $B $S PROF_ALPHA=54 ) &
( run reg22_c2 6 14 $B $S PROF_ALPHA=22 PROF_CROSS=2; run reg54_c2 6 14 $B $S PROF_ALPHA=54 PROF_CROSS=2 ) &
# 2. front audit
( run aud59_f0 8 16 $B PROF_ALPHA=59; run aud30_f0 8 14 $B $S PROF_ALPHA=30 ) &
( run aud59_f1 8 16 $B PROF_ALPHA=59 PROF_FRONTSAFE=1; run aud30_f1 8 14 $B $S PROF_ALPHA=30 PROF_FRONTSAFE=1 ) &
run aud63_f1 24 14 $B $S PROF_ALPHA=63 PROF_FRONTSAFE=1 &
# 3. overtaking pairs
run x27 8 14 $B $S PROF_ALPHA=27 PROF_CROSS=1 &
run x59 12 14 $B $S PROF_ALPHA=59 PROF_CROSS=1 &
run x63 22 14 $B $S PROF_ALPHA=63 PROF_CROSS=1 &
wait
echo "finished $(date -u)" >> $LOG
