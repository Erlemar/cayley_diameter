#!/bin/bash
# credit game on the 47-letter word where xc59 failed, under several settings
cd /home/and-l/x10
W=30455011411413111401141141311140114114114550330
B="PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=/home/and-l/macro_table.txt PROF_VLOAN=30 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=59"
L=/home/and-l/x10/w47.log
: > $L
run() { name=$1; zone=$2; shift 2; ( echo "$name zone $zone: $(env $B PROF_WORD=$W "$@" timeout 3000 /home/and-l/profauto10d $zone 10 4 30 4 2>&1 | tail -1 | cut -c1-900)" >> $L ) & }
run cross0 14 PROF_CROSS=0
run x0 14 PROF_CROSS=1 PROF_XCRED=0
run x1 14 PROF_CROSS=1 PROF_XCRED=1
run x2 14 PROF_CROSS=1 PROF_XCRED=2
run x3 14 PROF_CROSS=1 PROF_XCRED=3
run x1 16 PROF_CROSS=1 PROF_XCRED=1
run x1 18 PROF_CROSS=1 PROF_XCRED=1
run x2 16 PROF_CROSS=1 PROF_XCRED=2
wait
echo done $(date -u) >> $L
