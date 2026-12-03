#!/bin/bash
# Compiled covering on the corrected stream: tables, a check against the Python covering at 13 letters, then 15 letters
# from c14 and the exact certificate at 3/4.
H=/home/and-l; D=$H/corr; C=$H/codex/shift10; LOG=$D/cover15.log
export SEAM_BLOCKS=1
cd $D
g++ -O2 -fopenmp -o cover15 cover15.cpp 2> build_cover15.err || { echo "build failed" >> $LOG; exit 1; }
echo "started $(date -u)" >> $LOG
python3 mk_seamtab.py fail_blk63_r1.txt alive_blk63.txt 4 seamtab.txt seamfail.txt >> $LOG 2>&1
# check: 13 letters from c12, both ways
( python3 cover_ctx_b.py fail_blk63_r1.txt c12.txt 63 4 13 c13_py.txt 2>&1 | head -2 | cut -c1-200 | sed 's/^/python 13: /' >> $LOG ) &
./cover15 c12.txt 12 seamtab.txt seamfail.txt c13_cc.txt 2>&1 | sed 's/^/compiled 13: /' >> $LOG
wait
echo "check 13: python $(sort c13_py.txt | sha256sum | cut -c1-32) lines $(wc -l < c13_py.txt); compiled $(sort c13_cc.txt | sha256sum | cut -c1-32) lines $(wc -l < c13_cc.txt)  $(date -u)" >> $LOG
[ "$(sort c13_py.txt | sha256sum)" = "$(sort c13_cc.txt | sha256sum)" ] || { echo "CHECK FAILED: the two coverings differ" >> $LOG; exit 1; }
echo "check passed" >> $LOG
N=15; NUM=3; DEN=4; W=$D/c15.txt
./cover15 c14.txt 14 seamtab.txt seamfail.txt $W 2>&1 | sed 's/^/compiled 15: /' >> $LOG
E=$(wc -l < $W); echo "length $N: windows $E sha256 $(sha256sum $W | cut -c1-64) $(date -u)" >> $LOG
V=$(cut -c1-$((N-1)) $W | sort -u -S 20G > $D/pre$N.txt; cut -c2-$N $W | sort -u -S 20G | sort -m -u - $D/pre$N.txt | wc -l); rm -f $D/pre$N.txt
echo "length $N: vertices $V" >> $LOG
$C/mean $N $NUM $DEN $W $D/H$N.txt $E $V > $D/mean$N.out 2> $D/mean$N.err; echo "length $N: solver exit $? $(tail -2 $D/mean$N.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG
[ -f $D/H$N.txt ] && { echo "length $N: potential sha256 $(sha256sum $D/H$N.txt | cut -c1-64)" >> $LOG
  python3 -B $C/verify_tight_ring_mean.py $W $D/H$N.txt --length $N --bound $NUM/$DEN --edges $E > $D/verify$N.out 2>&1; echo "length $N: verifier exit $? $(tail -2 $D/verify$N.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG; }
echo "finished $(date -u)" >> $LOG
