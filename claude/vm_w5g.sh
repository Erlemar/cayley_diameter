#!/bin/bash
# Width 5, corrected grammar, gap credit start 3, strong state set: masks 62 and 30 on w4dfc, 48 threads and 45 GB each.
H=/home/and-l; X=$H/w5g; mkdir -p $X; L=$X/w5g.log
B="SEG_T=5 PROF_GW=1 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_DUMPCLEAN=1 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"
run() { name=$1; alpha=$2
  ( ulimit -v 45000000
    env $B OMP_NUM_THREADS=48 PROF_ALPHA=$alpha PROF_DUMP=$X/dump_$name.txt $H/profauto10b 16 10 5 30 3 12000000 1 > $X/$name.out 2>&1
    echo "$name: exit $? $(grep -a 'EMPTY' $X/$name.out | tail -1 | cut -c1-400) $(grep -a 'RESULT' $X/$name.out | tail -1)  $(date -u)" >> $L ) & }
echo "started $(date -u)" >> $L
run w5g62 62
run w5g30 30
wait
echo "finished $(date -u)" >> $L
