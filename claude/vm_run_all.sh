#!/bin/bash
# Everything heavy, unattended, on the cloud machine w4dfb (2026-11-24).
H=/home/and-l; D=$H/p30; mkdir -p $D; LOG=$D/pipeline.log; exec >> $LOG 2>&1
echo "started $(date -u)"
# closing stage for one alphabet whose checked dump exists: round 0, bad windows, failing contexts, covering with contexts
closing() { AL=$1; DUMP=$2; TAG=$3
  $H/dump_reduce $DUMP $D/red_$TAG.txt 1
  SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=30 $H/seamtest8g $D/red_$TAG.txt $D/seam_${TAG}_r0.txt $AL 6 40 100000 1 > $D/seam_${TAG}_r0.out 2>&1
  echo "$TAG round 0: $(tail -1 $D/seam_${TAG}_r0.out) $(date -u)"
  python3 $H/cover_check4.py $D/seam_${TAG}_r0.txt $AL 6 2 4 - $D/alive_$TAG.txt 2>&1 | grep -v '^    ' | head -4 | cut -c1-200
  wc -l $D/alive_$TAG.txt
  python3 $H/max_mean_g.py $D/alive_$TAG.txt | tail -1
  SEAM_FAILLIST=$D/fail_$TAG.txt SEAM_FACTORS=$D/alive_$TAG.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=30 $H/seamtest8g $D/red_$TAG.txt $D/seam_${TAG}_all.txt $AL 6 40 100000 0 > $D/seam_${TAG}_all.out 2>&1
  echo "$TAG failing contexts: $(head -1 $D/seam_${TAG}_all.out) $(date -u)"
  python3 $H/cover_ctx.py $D/fail_$TAG.txt $D/alive_$TAG.txt $AL 4 12 $D/c12_$TAG.txt 2>&1 | head -2 | cut -c1-250
  python3 $H/max_mean_g.py $D/c12_$TAG.txt | tail -1
  echo "$TAG done $(date -u)"; }
search() { AL=$1; ZONE=$2; TAG=$3; shift; shift; shift
  env "$@" PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=$AL PROF_OUT=$D/$TAG.word PROF_DUMP=$D/dump_$TAG.txt PROF_DUMPCLEAN=1 OMP_NUM_THREADS=30 $H/profauto9p $ZONE 10 4 30 4 12000000 1 > $D/read_$TAG.out 2>&1
  echo "$TAG search: $(grep 'verification\|RESULT' $D/read_$TAG.out | tail -2 | tr '\n' ' ') $(date -u)"
  grep -q 'RESULT: closed' $D/read_$TAG.out; }
# 1. the two small alphabets
search 59 16 a59 && closing 59 $D/dump_a59.txt a59
search 30 14 a30 PROF_GCAP=0 PROF_GMAX2=2 PROF_MACW=3 PROF_MACMIN=3 PROF_DIRT=2 && closing 30 $D/dump_a30.txt a30
# 2. all six letters
search 63 14 a63 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 && closing 63 $D/dump_a63.txt a63
echo "finished $(date -u)"
