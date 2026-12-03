#!/bin/bash
# width four with the triple admitted (PROF_BLOCKS=1) and the front audit switch
H=/home/and-l; D=$H/x10; LOG=$D/x10.log
g++ -O2 -fopenmp -o $H/profauto10b $H/profauto10.cpp 2> $D/build_b.err || { echo "build b failed" >> $LOG; exit 1; }
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1"
S="PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { TAG=$1; TH=$2; ZONE=$3; shift; shift; shift
  env "$@" PROF_DUMP=$D/dump_$TAG.txt PROF_OUT=$D/$TAG.word OMP_NUM_THREADS=$TH timeout 36h $H/profauto10b $ZONE 10 4 30 4 12000000 1 > $D/$TAG.out 2>&1
  echo "$TAG: $(grep 'EMPTY\|verification\|RESULT' $D/$TAG.out | tail -3 | tr '\n' ' ' | cut -c1-400) $(date -u)" >> $LOG; }
run blk59 6 16 $B PROF_ALPHA=59 PROF_BLOCKS=1 PROF_FRONTSAFE=1 &
run blk30 6 14 $B $S PROF_ALPHA=30 PROF_BLOCKS=1 PROF_FRONTSAFE=1 &
run blk63 24 14 $B $S PROF_ALPHA=63 PROF_BLOCKS=1 PROF_FRONTSAFE=1 &
wait
