#!/bin/bash
# Width 5, corrected grammar, mask 30: round 1 on w4dfd (768 GB).  Reading inside the bad words of round 0 with a
# 4-letter unfolding, reduction, seam test with the list of failing contexts.  Memory cap 300 GB for the reading.
H=/home/and-l; X=$H/w5r1; L=$X/w5g30_r1.log
export SEAM_BLOCKS=1
echo "started $(date -u)" >> $L
( ulimit -v 300000000
  env SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=30 \
      PROF_FACTLOOSE=1 PROF_FACTORS=$X/alive_w5g30.txt PROF_UNFOLD=4 PROF_DUMP=$X/dump_w5g30_r1.txt OMP_NUM_THREADS=40 \
      $H/profauto10b 16 10 5 30 3 12000000 0 > $X/read_w5g30_r1.out 2>&1
  echo "round 1 reading: exit $? $(grep 'verification\|RESULT' $X/read_w5g30_r1.out | tail -2 | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $L )
grep -q 'RESULT: closed' $X/read_w5g30_r1.out || { echo "round 1 reading did not close" >> $L; exit 1; }
$X/dump_reduce $X/dump_w5g30_r1.txt $X/red_w5g30_r1.txt 1 | tail -1 >> $L
SEAM_GW=1 SEAM_FAILLIST=$X/fail_w5g30_r1.txt SEAM_FACTORS=$X/alive_w5g30.txt SEAM_ANYTAG=1 SEG_T=5 OMP_NUM_THREADS=40 $X/seamtest8b $X/red_w5g30_r1.txt $X/seam_w5g30_r1.txt 30 6 40 100000 0 > $X/seam_w5g30_r1.out 2>&1
echo "failing contexts: exit $? $(head -1 $X/seam_w5g30_r1.out | cut -c1-200) $(tail -1 $X/seam_w5g30_r1.out | cut -c1-200) $(date -u)" >> $L
echo "finished $(date -u)" >> $L
