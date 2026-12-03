#!/bin/bash
# Width four, corrected grammar, after the seam tester fix: round 1 on w4dfd (768 GB).  Reading inside the corrected
# bad words alive_blk63c.txt with a 4-letter unfolding, then the reduction.  The seam test with seamtest8c follows.
H=/home/and-l; X=$H/fixr1; L=$X/fix_r1.log
echo "started $(date -u)" >> $L
( ulimit -v 450000000
  env PROF_FACTLOOSE=1 PROF_FACTORS=$X/alive_blk63c.txt PROF_UNFOLD=4 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=63 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_DUMP=$X/dump_blk63c_r1.txt PROF_DUMPCLEAN=1 OMP_NUM_THREADS=64 \
      $H/profauto10b 14 10 4 30 4 12000000 0 > $X/read_blk63c_r1.out 2>&1
  echo "round 1 reading: exit $? $(grep 'verification\|RESULT' $X/read_blk63c_r1.out | tail -2 | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $L )
grep -q 'RESULT: closed' $X/read_blk63c_r1.out || { echo "round 1 reading did not close" >> $L; exit 1; }
$H/w5r1/dump_reduce $X/dump_blk63c_r1.txt $X/red_blk63c_r1.txt 1 | tail -1 >> $L
echo "reduced dump sha256 $(sha256sum $X/red_blk63c_r1.txt | cut -c1-64) $(date -u)" >> $L
echo "finished $(date -u)" >> $L
