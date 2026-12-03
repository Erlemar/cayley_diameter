#!/bin/bash
# Width 5, corrected grammar (triple admitted, front-safe), gap credit (letter (h;g) gets T + g - 1, start 3,
# TILING_MODEL 35.2), all six letters and the two five-letter alphabets.  Memory capped so the machine cannot hang.
H=/home/and-l; X=$H/w5c; mkdir -p $X; L=$X/w5c.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { name=$1; alpha=$2; th=$3; memkb=$4
  ( ulimit -v $memkb
    env $B OMP_NUM_THREADS=$th PROF_ALPHA=$alpha PROF_DUMP=$X/dump_$name.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/$name.out 2>&1
    echo "$name: exit $? $(grep -a 'EMPTY' $X/$name.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/$name.out | tail -1)  $(date -u)" >> $L ) & }
echo "started $(date -u)" >> $L
run w5c63 63 56 55000000
run w5c62 62 20 15000000
run w5c30 30 16 12000000
wait
echo "finished $(date -u)" >> $L
