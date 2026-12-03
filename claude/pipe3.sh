#!/bin/bash
# Round 0 and refinement rounds with the search of 2026-11-24 (contexts of any depth, unfolding, tags).
# usage: pipe3.sh DIR EXE SEAMTEST DUMPREDUCE PYTHON ROUND THREADS T ALPHA ZONE UNFOLD [NODES=300000] [MAXP=200]
#   engine settings come from the environment (PROF_DIRT, PROF_GMAX2, ...; SEAM_GW, SEAM_BONUS for the closing parts)
#   round 0: all words; round R >= 1: words inside DIR/alive_(R-1).txt (PROF_FACTLOOSE)
DIR=$1; EXE=$2; ST=$3; RED=$4; PY=$5; R=$6; TH=$7; T=$8; AL=$9; ZONE=${10}; UNF=${11}; NODES=${12:-300000}; MAXP=${13:-200}
PREV=$((R-1)); C0=${C0:-4}
if [ "$R" -ge 1 ]; then export PROF_FACTLOOSE=1; export PROF_FACTORS=$DIR/alive_$PREV.txt; export SEAM_FACTORS=$DIR/alive_$PREV.txt; ALLOWED=$DIR/alive_$PREV.txt; else ALLOWED=-; fi
SEG_T=$T PROF_MACRO=$DIR/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=$AL PROF_TAGS=1 PROF_MINDEP=0 PROF_UNFOLD=$UNF PROF_DUMP=$DIR/dump_r$R.txt PROF_DUMPCLEAN=1 OMP_NUM_THREADS=$TH $EXE $ZONE 10 $T 30 $C0 6000000 0 > $DIR/read_r$R.out 2>&1
tail -3 $DIR/read_r$R.out | cut -c1-160
grep -q "RESULT: closed" $DIR/read_r$R.out || { echo "the reading search did not close"; exit 1; }
$RED $DIR/dump_r$R.txt $DIR/dump_r${R}_red.txt 0
SEG_T=$T OMP_NUM_THREADS=$TH $ST $DIR/dump_r${R}_red.txt $DIR/seam_r$R.txt $AL 6 $MAXP $NODES 1 > $DIR/seam_r$R.out 2>&1
tail -1 $DIR/seam_r$R.out | cut -c1-200
awk '{u[$13>0 ? "undecided" : ($12>0 ? "failed" : "universal")]++} END {for (k in u) printf "%s %d  ", k, u[k]; print ""}' $DIR/seam_r$R.txt
$PY $DIR/cover_check4.py $DIR/seam_r$R.txt $AL 6 2 $T $ALLOWED $DIR/alive_$R.txt 2>&1 | grep -v "^    " | cut -c1-200 | head -6
wc -l $DIR/alive_$R.txt | cut -c1-40
echo "round $R finished"
