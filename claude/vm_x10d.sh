#!/bin/bash
# overtaking pairs with one more credit for every overtaken row (PROF_XCRED=1); own binary profauto10d
H=/home/and-l; D=$H/x10; LOG=$D/x10.log
g++ -O2 -fopenmp -o $H/profauto10d $H/profauto10d.cpp 2> $D/build_d.err || { echo "build d failed" >> $LOG; exit 1; }
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1"
S="PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { TAG=$1; TH=$2; shift; shift
  env "$@" PROF_DUMP=$D/dump_$TAG.txt PROF_OUT=$D/$TAG.word OMP_NUM_THREADS=$TH timeout 20h $H/profauto10d 14 10 4 30 4 12000000 1 > $D/$TAG.out 2>&1
  echo "$TAG: $(grep 'EMPTY\|verification\|RESULT' $D/$TAG.out | tail -3 | tr '\n' ' ' | cut -c1-400) $(date -u)" >> $LOG; }
run xc27 3 $B $S PROF_ALPHA=27 PROF_CROSS=1 PROF_XCRED=1 &
run xc59 3 $B $S PROF_ALPHA=59 PROF_CROSS=1 PROF_XCRED=1 &
run xc63 4 $B $S PROF_ALPHA=63 PROF_CROSS=1 PROF_XCRED=1 &
run xc59b 3 $B $S PROF_ALPHA=59 PROF_CROSS=1 PROF_XCRED=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 &
wait
