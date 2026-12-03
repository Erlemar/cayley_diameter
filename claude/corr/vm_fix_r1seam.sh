#!/bin/bash
# Width four, corrected grammar, fixed tester: round 1 seam test, tables, compiled covers 11 to 15, certificates.
# Runs on w4dfc.  Waits for the reduced round 1 dump (copied from w4dfd, marker file red_ready) and for the
# width-five round 0 reruns to end.
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/fix_r1seam.log
export SEAM_BLOCKS=1
while [ ! -f $F/red_ready ]; do sleep 60; done
while pgrep -f "[v]m_w5_r0c_u.sh" > /dev/null; do sleep 60; done
echo "started $(date -u); reduced dump sha256 $(sha256sum $F/red_blk63c_r1.txt | cut -c1-64)" >> $L
SEAM_FAILLIST=$F/fail_blk63c_r1.txt SEAM_FACTORS=$F/alive_blk63c.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=94 $D/seamtest8c $F/red_blk63c_r1.txt $F/seam_blk63c_r1.txt 63 6 40 100000 0 > $F/seam_blk63c_r1.out 2>&1
echo "round 1 seam test: exit $? $(head -1 $F/seam_blk63c_r1.out | cut -c1-120) $(tail -1 $F/seam_blk63c_r1.out | cut -c1-200) $(date -u)" >> $L
cd $F
python3 $D/mk_seamtab.py fail_blk63c_r1.txt alive_blk63c.txt 4 seamtab_c.txt seamfail_c.txt >> $L 2>&1
# covers: 10 -> 11 -> ... -> 15 with the compiled step; check of the 12-letter list against the Python covering
cp alive_blk63c.txt cc10.txt
for LL in 10 11 12 13 14; do N=$((LL+1))
  $D/cover15 cc$LL.txt $LL seamtab_c.txt seamfail_c.txt cc$N.txt 2>&1 | tail -2 | sed "s/^/compiled $N: /" >> $L
  echo "length $N: sorted sha256 $(sort -S 30G cc$N.txt | sha256sum | cut -c1-64) lines $(wc -l < cc$N.txt) $(date -u)" >> $L
done
python3 $D/cover_ctx_b.py fail_blk63c_r1.txt alive_blk63c.txt 63 4 12 cc12_py.txt 2>&1 | head -2 | cut -c1-200 | sed 's/^/python 12: /' >> $L
echo "check 12: python sorted $(sort -S 8G cc12_py.txt | sha256sum | cut -c1-32) lines $(wc -l < cc12_py.txt); compiled sorted $(sort -S 8G cc12.txt | sha256sum | cut -c1-32) lines $(wc -l < cc12.txt)" >> $L
for cfg in "12 1 1" "14 1 1" "15 3 4"; do set -- $cfg; N=$1; NUM=$2; DEN=$3; W=$F/cc$N.txt
  python3 $D/max_mean_g.py $W | tail -1 | sed "s/^/length $N: /" >> $L
  E=$(wc -l < $W)
  V=$(cut -c1-$((N-1)) $W | sort -u -S 20G > $F/pre$N.txt; cut -c2-$N $W | sort -u -S 20G | sort -m -u - $F/pre$N.txt | wc -l); rm -f $F/pre$N.txt
  echo "length $N: windows $E vertices $V" >> $L
  $C/mean $N $NUM $DEN $W $F/HH$N.txt $E $V > $F/mean$N.out 2> $F/mean$N.err; echo "length $N: solver at $NUM/$DEN exit $? $(tail -1 $F/mean$N.out | cut -c1-200) $(date -u)" >> $L
  [ -f $F/HH$N.txt ] && { python3 -B $C/verify_tight_ring_mean.py $W $F/HH$N.txt --length $N --bound $NUM/$DEN --edges $E > $F/verify$N.out 2>&1; echo "length $N: verifier exit $? $(tail -1 $F/verify$N.out | cut -c1-250) $(date -u)" >> $L
    $D/tight_cc $W $F/HH$N.txt $N $NUM $DEN $F/tt$N.txt 2>&1 | tail -2 | sed "s/^/length $N tight: /" >> $L; head -6 $F/tt$N.txt | tr '\n' ' ' >> $L; echo >> $L; }
done
echo "finished $(date -u)" >> $L
