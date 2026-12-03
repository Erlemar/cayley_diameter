#!/bin/bash
# One round of the refinement of the covering argument, for any width and alphabet.
# usage: refine_round2.sh DIR EXE SEAMTEST PYTHON ROUND THREADS T ALPHA [NODES=3000000] [MAXP=200]
#   DIR/alive_(ROUND-1).txt = bad windows on closed walks after the previous round (ring order, 10 letters)
DIR=$1; EXE=$2; ST=$3; PY=$4; R=$5; TH=$6; T=$7; AL=$8; NODES=${9:-3000000}; MAXP=${10:-200}
PREV=$((R-1))
SEG_T=$T PROF_MACRO=$DIR/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=$AL PROF_TAGS=1 PROF_FACTORS=$DIR/alive_$PREV.txt PROF_DUMP=$DIR/dump_r$R.txt OMP_NUM_THREADS=$TH $EXE 16 10 $T 30 4 600000 0 > $DIR/read_r$R.out 2>&1
tail -3 $DIR/read_r$R.out | cut -c1-200
SEAM_FACTORS=$DIR/alive_$PREV.txt SEG_T=$T OMP_NUM_THREADS=$TH $ST $DIR/dump_r$R.txt $DIR/seam_r$R.txt $AL 6 $MAXP $NODES 1 > $DIR/seam_r$R.out 2>&1
tail -1 $DIR/seam_r$R.out | cut -c1-200
$PY $DIR/cover_check4.py $DIR/seam_r$R.txt $AL 6 2 $T $DIR/alive_$PREV.txt $DIR/alive_$R.txt 2>&1 | grep -v "^    " | cut -c1-200 | head -6
wc -l $DIR/alive_$R.txt | cut -c1-40
