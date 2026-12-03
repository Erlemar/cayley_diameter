#!/bin/bash
# round 0 for one alphabet: dump of the reading search with tags (compact engine), then closing tests with the memo
# usage: pipe2.sh ALPHA T THREADS [BONUS=0]
AL=$1; T=$2; TH=$3; B=${4:-0}
D=/home/and-l/p17; mkdir -p $D
if [ ! -s $D/dump_T${T}_a$AL.txt ]; then
SEG_T=$T PROF_MACRO=/home/and-l/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=$AL PROF_TAGS=1 PROF_MINDEP=5 PROF_DUMP=$D/dump_T${T}_a$AL.txt OMP_NUM_THREADS=$TH /home/and-l/profauto9i 16 10 $T 30 4 3000000 1 > $D/read_T${T}_a$AL.out 2>&1
fi
SEAM_BONUS=$B SEG_T=$T OMP_NUM_THREADS=$TH /home/and-l/seamtest8b $D/dump_T${T}_a$AL.txt $D/seam_T${T}_a${AL}_B$B.txt $AL 6 60 300000 1 > $D/seam_T${T}_a${AL}_B$B.out 2>&1
echo exit >> $D/seam_T${T}_a${AL}_B$B.out
