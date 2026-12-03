#!/bin/bash
# One refinement round of the covering argument with the engine settings of 2026-11-24.
# usage: refine_round3.sh DIR EXE SEAMTEST PYTHON ROUND THREADS T ALPHA ZONE [NODES=300000] [MAXP=60]
#   engine settings come from the environment (PROF_DIRT, PROF_GMAX2, PROF_MACW, PROF_MACMIN, PROF_GCAP, PROF_GW, ...);
#   closing settings too (SEAM_GW, SEAM_BONUS).  DIR/alive_(ROUND-1).txt = bad windows on closed walks so far.
DIR=$1; EXE=$2; ST=$3; PY=$4; R=$5; TH=$6; T=$7; AL=$8; ZONE=$9; NODES=${10:-300000}; MAXP=${11:-60}
PREV=$((R-1)); C0=${C0:-4}
SEG_T=$T PROF_MACRO=$DIR/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=$AL PROF_TAGS=1 PROF_FACTORS=$DIR/alive_$PREV.txt PROF_DUMP=$DIR/dump_r$R.txt PROF_DUMPCLEAN=1 OMP_NUM_THREADS=$TH $EXE $ZONE 10 $T 30 $C0 3000000 0 > $DIR/read_r$R.out 2>&1
tail -3 $DIR/read_r$R.out | cut -c1-200
grep -q "RESULT: closed" $DIR/read_r$R.out || { echo "the reading search did not close"; exit 1; }
SEAM_FACTORS=$DIR/alive_$PREV.txt SEG_T=$T OMP_NUM_THREADS=$TH $ST $DIR/dump_r$R.txt $DIR/seam_r$R.txt $AL 6 $MAXP $NODES 1 > $DIR/seam_r$R.out 2>&1
tail -1 $DIR/seam_r$R.out | cut -c1-200
$PY $DIR/cover_check4.py $DIR/seam_r$R.txt $AL 6 2 $T $DIR/alive_$PREV.txt $DIR/alive_$R.txt 2>&1 | grep -v "^    " | cut -c1-200 | head -6
wc -l $DIR/alive_$R.txt | cut -c1-40
