#!/bin/bash
# Corrected width-four pipeline, from round 1 on, on w4dfb (256 GB): the unfolding ran out of memory on w4dfc.
H=/home/and-l; D=$H/corr; C=$H/codex/shift10; LOG=$D/corr_r1.log
export SEAM_BLOCKS=1
g++ -O2 -fopenmp -o $D/seamtest8b $D/seamtest8b.cpp 2> $D/build_seam.err || { echo "seamtest build failed" >> $LOG; exit 1; }
g++ -O2 -o $D/dump_reduce $D/dump_reduce.cpp 2> $D/build_red.err || { echo "dump_reduce build failed" >> $LOG; exit 1; }
cp $D/_vm_seam_lib4.py $D/seam_lib4.py 2>/dev/null
echo "started $(date -u)" >> $LOG
TAG=blk63
PROF_FACTLOOSE=1 PROF_FACTORS=$D/alive_$TAG.txt PROF_UNFOLD=4 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2 PROF_ALPHA=63 PROF_BLOCKS=1 PROF_FRONTSAFE=1 PROF_DUMP=$D/dump_${TAG}_r1.txt PROF_DUMPCLEAN=1 OMP_NUM_THREADS=32 $H/profauto10b 14 10 4 30 4 12000000 0 > $D/read_${TAG}_r1.out 2>&1
echo "round 1 reading: exit $? $(grep 'verification\|RESULT' $D/read_${TAG}_r1.out | tail -2 | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG
grep -q 'RESULT: closed' $D/read_${TAG}_r1.out || { echo "round 1 reading did not close" >> $LOG; exit 1; }
$D/dump_reduce $D/dump_${TAG}_r1.txt $D/red_${TAG}_r1.txt 1 | tail -1 >> $LOG
SEAM_FAILLIST=$D/fail_${TAG}_r1.txt SEAM_FACTORS=$D/alive_$TAG.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=32 $D/seamtest8b $D/red_${TAG}_r1.txt $D/seam_${TAG}_r1.txt 63 6 40 100000 0 > $D/seam_${TAG}_r1.out 2>&1
echo "failing contexts: $(head -1 $D/seam_${TAG}_r1.out | cut -c1-200) $(date -u)" >> $LOG
for cfg in "12 alive_$TAG.txt 1 1" "14 c12.txt 1 1" "17 c14.txt 3 4"; do set -- $cfg; N=$1; NUM=$3; DEN=$4; W=$D/c$N.txt
  python3 $D/cover_ctx_b.py $D/fail_${TAG}_r1.txt $D/$2 63 4 $N $W 2>&1 | head -2 | cut -c1-200 >> $LOG
  python3 $D/max_mean_g.py $W | tail -1 >> $LOG
  E=$(wc -l < $W); echo "length $N: windows $E sha256 $(sha256sum $W | cut -c1-64) $(date -u)" >> $LOG
  V=$(cut -c1-$((N-1)) $W | sort -u -S 10G > $D/pre$N.txt; cut -c2-$N $W | sort -u -S 10G | sort -m -u - $D/pre$N.txt | wc -l); rm -f $D/pre$N.txt
  echo "length $N: vertices $V" >> $LOG
  $C/mean $N $NUM $DEN $W $D/H$N.txt $E $V > $D/mean$N.out 2> $D/mean$N.err; echo "length $N: solver exit $? $(tail -2 $D/mean$N.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG
  [ -f $D/H$N.txt ] && { echo "length $N: potential sha256 $(sha256sum $D/H$N.txt | cut -c1-64)" >> $LOG
    python3 -B $C/verify_tight_ring_mean.py $W $D/H$N.txt --length $N --bound $NUM/$DEN --edges $E > $D/verify$N.out 2>&1; echo "length $N: verifier exit $? $(tail -2 $D/verify$N.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG; }
done
echo "finished $(date -u)" >> $LOG
