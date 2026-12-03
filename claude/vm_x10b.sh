#!/bin/bash
# overtaking pairs with a gap credit of the opposite sign (a letter gets T - g + 1)
H=/home/and-l; D=$H/x10; LOG=$D/x10.log
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1"
S="PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { TAG=$1; TH=$2; C0=$3; shift; shift; shift
  env "$@" PROF_DUMP=$D/dump_$TAG.txt PROF_OUT=$D/$TAG.word OMP_NUM_THREADS=$TH timeout 20h $H/profauto10 14 10 4 30 $C0 12000000 1 > $D/$TAG.out 2>&1
  echo "$TAG: $(grep 'EMPTY\|verification\|RESULT' $D/$TAG.out | tail -3 | tr '\n' ' ' | cut -c1-400) $(date -u)" >> $LOG; }
run gm59_x 4 4 $B $S PROF_ALPHA=59 PROF_CROSS=1 PROF_GW=-1 &
run gm27_x 4 4 $B $S PROF_ALPHA=27 PROF_CROSS=1 PROF_GW=-1 &
run gm59_n 4 4 $B $S PROF_ALPHA=59 PROF_GW=-1 &
wait
