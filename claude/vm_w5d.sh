#!/bin/bash
# Width 5, corrected grammar (triple admitted, front-safe), gap credit with start 3, all six letters, on w4dfd
# (n2-highmem-96, 768 GB).  Cheaper state set than vm_w5c.sh: swapped bonds only, one open pair
# (PROF_BONDONLY=1 PROF_DIRT=1 PROF_GMAX2=6, TILING_MODEL 35), zone 16.  This setting found no failing word on the
# block-free grammar but did not close inside 4 hours on 28 cores.
H=/home/and-l; X=$H/w5d; mkdir -p $X; L=$X/w5d.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_BONDONLY=1 PROF_DIRT=1 PROF_GMAX2=6"
echo "started $(date -u)" >> $L
( ulimit -v 700000000
  env $B OMP_NUM_THREADS=96 PROF_ALPHA=63 PROF_DUMP=$X/dump_w5d63.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/w5d63.out 2>&1
  echo "w5d63: exit $? $(grep -a 'EMPTY' $X/w5d63.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/w5d63.out | tail -1)  $(date -u)" >> $L )
echo "finished $(date -u)" >> $L
