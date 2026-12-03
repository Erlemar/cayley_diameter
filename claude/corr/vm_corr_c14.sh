#!/bin/bash
# Corrected width-four pipeline on w4dfb (256 GB): covering at 14 and 17 letters and their certificates.
# Inputs copied from w4dfc: fail_blk63_r1.txt, c12.txt.
H=/home/and-l; D=$H/corr; C=$H/codex/shift10; LOG=$D/corr_c14.log
export SEAM_BLOCKS=1
TAG=blk63
echo "started $(date -u)" >> $LOG
for cfg in "14 c12.txt 1 1" "17 c14.txt 3 4"; do set -- $cfg; N=$1; NUM=$3; DEN=$4; W=$D/c$N.txt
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
