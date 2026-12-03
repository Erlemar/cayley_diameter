#!/bin/bash
# Width 5, corrected grammar, gap credit start 3, all six letters, strong state set without gadget cache, 96 threads,
# cap 700 GB, on w4dfd.  Same settings as w5c63 on w4dfc (56 threads, cap 55 GB).
H=/home/and-l; X=$H/w5f; mkdir -p $X; L=$X/w5f.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=63"
echo "started $(date -u)" >> $L
( ulimit -v 700000000
  env $B OMP_NUM_THREADS=96 PROF_DUMP=$X/dump_w5f63.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/w5f63.out 2>&1
  echo "w5f63: exit $? $(grep -a 'EMPTY' $X/w5f63.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/w5f63.out | tail -1)  $(date -u)" >> $L )
echo "finished $(date -u)" >> $L
