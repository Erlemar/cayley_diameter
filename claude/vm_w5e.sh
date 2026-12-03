#!/bin/bash
# Width 5, corrected grammar, gap credit start 3, all six letters, STRONG state set (PROF_DIRT=2 PROF_GMAX2=4), on
# w4dfd (768 GB).  Two variants to compare speed: without the gadget cache (as on w4dfc) and with a large cache.
H=/home/and-l; X=$H/w5e; mkdir -p $X; L=$X/w5e.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=63"
echo "started $(date -u)" >> $L
run() { name=$1; th=$2; shift 2
  ( ulimit -v 340000000
    env $B OMP_NUM_THREADS=$th "$@" PROF_DUMP=$X/dump_$name.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/$name.out 2>&1
    echo "$name: exit $? $(grep -a 'EMPTY' $X/$name.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/$name.out | tail -1)  $(date -u)" >> $L ) & }
run nocache 48 PROF_GCAP=0
run cache 48 PROF_GCAP=200000000
wait
echo "finished $(date -u)" >> $L
