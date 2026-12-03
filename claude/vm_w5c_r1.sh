#!/bin/bash
# Width 5, corrected grammar, FIXED seam tester: round 1 for masks 30 and 62 on w4dfd.  Reading inside the corrected
# bad words (alive_w5gNNc.txt) with a 4-letter unfolding, reduction, seam test with seamtest8c and failing contexts.
H=/home/and-l; X=$H/w5r1c; mkdir -p $X; L=$X/w5c_r1.log
export SEAM_BLOCKS=1
scp -q -o StrictHostKeyChecking=no and-l@10.128.0.52:/home/and-l/w5g/alive_w5g30c.txt and-l@10.128.0.52:/home/and-l/w5g/alive_w5g62c.txt and-l@10.128.0.52:/home/and-l/corr/seamtest8c $X/ || { echo "copy failed" >> $L; exit 1; }
echo "started $(date -u); alive30 $(wc -l < $X/alive_w5g30c.txt) alive62 $(wc -l < $X/alive_w5g62c.txt)" >> $L
run() { A=$1
  ( ulimit -v 260000000
    env SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=$A \
        PROF_FACTLOOSE=1 PROF_FACTORS=$X/alive_w5g${A}c.txt PROF_UNFOLD=4 PROF_DUMP=$X/dump_w5g${A}c_r1.txt OMP_NUM_THREADS=40 \
        $H/profauto10b 16 10 5 30 3 12000000 0 > $X/read_w5g${A}c_r1.out 2>&1
    echo "mask $A round 1 reading: exit $? $(grep 'verification\|RESULT' $X/read_w5g${A}c_r1.out | tail -2 | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $L )
  grep -q 'RESULT: closed' $X/read_w5g${A}c_r1.out || { echo "mask $A round 1 reading did not close" >> $L; return; }
  $H/w5r1/dump_reduce $X/dump_w5g${A}c_r1.txt $X/red_w5g${A}c_r1.txt 1 | tail -1 >> $L
  SEAM_GW=1 SEAM_FAILLIST=$X/fail_w5g${A}c_r1.txt SEAM_FACTORS=$X/alive_w5g${A}c.txt SEAM_ANYTAG=1 SEG_T=5 OMP_NUM_THREADS=40 $X/seamtest8c $X/red_w5g${A}c_r1.txt $X/seam_w5g${A}c_r1.txt $A 6 40 100000 0 > $X/seam_w5g${A}c_r1.out 2>&1
  echo "mask $A failing contexts: exit $? $(head -1 $X/seam_w5g${A}c_r1.out | cut -c1-200) $(tail -1 $X/seam_w5g${A}c_r1.out | cut -c1-200) $(date -u)" >> $L; }
run 30 &
run 62 &
wait
echo "finished $(date -u)" >> $L
