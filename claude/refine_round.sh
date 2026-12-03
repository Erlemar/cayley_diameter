#!/bin/bash
# One round of the refinement of the covering argument (width 5, letters (1;1) and (2;1)).
# usage: refine_round.sh DIR EXE SEAMTEST PYTHON ROUND THREADS
#   DIR/alive_(ROUND-1).txt = bad windows on closed walks after the previous round (ring order, 10 letters)
# Steps: reading search restricted to words whose windows are all in that list (with tags, dump), closing tests against
# the functions of this smaller search, covering check inside the list.  Writes DIR/alive_ROUND.txt.
DIR=$1; EXE=$2; ST=$3; PY=$4; R=$5; TH=$6
PREV=$((R-1))
SEG_T=5 PROF_MACRO=$DIR/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=18 PROF_TAGS=1 PROF_FACTORS=$DIR/alive_$PREV.txt PROF_DUMP=$DIR/dump_r$R.txt OMP_NUM_THREADS=$TH $EXE 16 10 5 30 4 600000 0 > $DIR/read_r$R.out 2>&1
tail -3 $DIR/read_r$R.out | cut -c1-200
SEG_T=5 OMP_NUM_THREADS=$TH $ST $DIR/dump_r$R.txt $DIR/seam_r$R.txt 18 6 200 3000000 1 > $DIR/seam_r$R.out 2>&1
tail -1 $DIR/seam_r$R.out | cut -c1-200
$PY $DIR/cover_check4.py $DIR/seam_r$R.txt 18 6 2 5 $DIR/alive_$PREV.txt $DIR/alive_$R.txt 2>&1 | grep -v "^    " | cut -c1-200 | head -6
wc -l $DIR/alive_$R.txt | cut -c1-40
