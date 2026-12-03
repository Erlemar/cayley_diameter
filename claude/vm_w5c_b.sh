#!/bin/bash
# Width 5, corrected grammar, gap credit, all six letters: second copy on w4dfb (256 GB) with a high memory cap.
# Same settings as w5c63 in vm_w5c.sh, 32 threads.
H=/home/and-l; X=$H/w5c; mkdir -p $X; L=$X/w5c.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
echo "started $(date -u)" >> $L
( ulimit -v 230000000
  env $B OMP_NUM_THREADS=32 PROF_ALPHA=63 PROF_DUMP=$X/dump_w5c63.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/w5c63.out 2>&1
  echo "w5c63: exit $? $(grep -a 'EMPTY' $X/w5c63.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/w5c63.out | tail -1)  $(date -u)" >> $L )
echo "finished $(date -u)" >> $L
