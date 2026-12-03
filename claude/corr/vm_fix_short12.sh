#!/bin/bash
# Short boundary a = 12 on the corrected stream with the FIXED tester: seams with at most 4 rows after the pivot
# (COVER_MAXK=4), covers 10 -> 11 -> 12, Codex's solver and verifier at 25/24 (< 13/12), tight edges at the exact bound.
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/short12.log
export SEAM_BLOCKS=1
cd $F
echo "started $(date -u)" >> $L
COVER_MAXK=4 python3 $D/mk_seamtab.py fail_blk63c_r1.txt alive_blk63c.txt 4 seamtab_k4.txt seamfail_k4.txt >> $L 2>&1
cp alive_blk63c.txt k4_10.txt
for LL in 10 11; do N=$((LL+1)); $D/cover15 k4_$LL.txt $LL seamtab_k4.txt seamfail_k4.txt k4_$N.txt 2>&1 | tail -2 | sed "s/^/k4 compiled $N: /" >> $L; done
python3 $D/max_mean_g.py k4_12.txt | tail -1 | sed 's/^/k4 12: /' >> $L
E=$(wc -l < k4_12.txt)
V=$(cut -c1-11 k4_12.txt | sort -u -S 8G > prek4.txt; cut -c2-12 k4_12.txt | sort -u -S 8G | sort -m -u - prek4.txt | wc -l); rm -f prek4.txt
echo "k4 12: windows $E vertices $V sorted sha256 $(sort -S 8G k4_12.txt | sha256sum | cut -c1-64)" >> $L
for b in "1 1" "25 24"; do set -- $b
  $C/mean 12 $1 $2 k4_12.txt HHk4_$1_$2.txt $E $V > meank4_$1_$2.out 2>&1; echo "k4 12: solver at $1/$2 exit $? $(tail -1 meank4_$1_$2.out | cut -c1-200)" >> $L
done
[ -f HHk4_25_24.txt ] && { python3 -B $C/verify_tight_ring_mean.py k4_12.txt HHk4_25_24.txt --length 12 --bound 25/24 --edges $E > verifyk4.out 2>&1; echo "k4 12: verifier at 25/24 exit $? $(tail -1 verifyk4.out | cut -c1-250)" >> $L; }
[ -f HHk4_1_1.txt.cycle ] && echo "k4 12: cycle at 1/1, letters $(cut -c1 HHk4_1_1.txt.cycle | tr -d '\n' | cut -c1-200)" >> $L
echo "finished $(date -u)" >> $L
