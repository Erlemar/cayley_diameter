#!/bin/bash
# Corrected width-four pipeline on w4dfc from the round 1 seam test on (red_blk63_r1.txt copied from w4dfb).
H=/home/and-l; D=$H/corr; C=$H/codex/shift10; LOG=$D/corr_r1.log
export SEAM_BLOCKS=1
TAG=blk63
echo "seam test started on w4dfc $(date -u)" >> $LOG
SEAM_FAILLIST=$D/fail_${TAG}_r1.txt SEAM_FACTORS=$D/alive_$TAG.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=70 $D/seamtest8b $D/red_${TAG}_r1.txt $D/seam_${TAG}_r1.txt 63 6 40 100000 0 > $D/seam_${TAG}_r1.out 2>&1
echo "failing contexts: exit $? $(head -1 $D/seam_${TAG}_r1.out | cut -c1-200) $(tail -1 $D/seam_${TAG}_r1.out | cut -c1-200) $(date -u)" >> $LOG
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
