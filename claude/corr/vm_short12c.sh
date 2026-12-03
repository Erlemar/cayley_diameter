#!/bin/bash
# a = 12 short boundary on the CORRECTED stream (triple admitted, front-safe): covering at 12 letters using only
# seams with at most 4 following rows; then the exact certificate at 25/24 < 13/12.
H=/home/and-l; D=$H/corr; M=$H/codex/shift10; LOG=$D/short12c.log; N=12; C=$D/k4c12.txt
export SEAM_BLOCKS=1
sed 's/GUARD = 2; MAXK = 6/GUARD = 2; MAXK = int(os.environ.get("COVER_MAXK", "6"))/; s/^import sys, collections$/import sys, collections, os/' $D/cover_ctx_b.py > $D/cover_ctx_bk.py
echo "patched lines: $(grep -c COVER_MAXK $D/cover_ctx_bk.py); started $(date -u)" >> $LOG
COVER_MAXK=4 python3 $D/cover_ctx_bk.py $D/fail_blk63_r1.txt $D/alive_blk63.txt 63 4 12 $C 2>&1 | head -2 | cut -c1-200 >> $LOG
python3 $D/max_mean_g.py $C | tail -1 >> $LOG
E=$(wc -l < $C); echo "k4 windows $E sha256 $(sha256sum $C | cut -c1-64) $(date -u)" >> $LOG
V=$(cut -c1-11 $C | sort -u > $D/preK.txt; cut -c2-12 $C | sort -u | sort -m -u - $D/preK.txt | wc -l); rm -f $D/preK.txt; echo "k4 vertices $V" >> $LOG
$M/mean $N 25 24 $C $D/Hk4.txt $E $V > $D/meank4.out 2> $D/meank4.err; echo "k4 solver exit $? $(tail -2 $D/meank4.out | tr '\n' ' ' | cut -c1-300)" >> $LOG
[ -f $D/Hk4.txt ] && { echo "k4 potential sha256 $(sha256sum $D/Hk4.txt | cut -c1-64)" >> $LOG
  python3 -B $M/verify_tight_ring_mean.py $C $D/Hk4.txt --length $N --bound 25/24 --edges $E > $D/verifyk4.out 2>&1; echo "k4 verifier exit $? $(tail -2 $D/verifyk4.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG; }
echo "finished $(date -u)" >> $LOG
