#!/bin/bash
# crossing letters with the general order code of the right-movers (PROF_GENR=1), block-free language
cd /home/and-l/x10
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=/home/and-l/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_CROSS=1 PROF_XCRED=1 PROF_GENR=1"
run() { name=$1; alpha=$2; dirt=$3; th=$4
  ( env $B OMP_NUM_THREADS=$th PROF_ALPHA=$alpha PROF_DIRT=$dirt PROF_DUMP=/home/and-l/x10/dump_$name.txt /home/and-l/profauto10g 14 10 4 30 4 12000000 1 > /home/and-l/x10/$name.out 2>&1
    echo "$name: $(grep -a 'EMPTY' /home/and-l/x10/$name.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' /home/and-l/x10/$name.out | tail -1)  $(date -u)" >> /home/and-l/x10/x10.log ) & }
run xg59 59 4 12
run xg63 63 4 16
run xg59d6 59 6 8
wait
