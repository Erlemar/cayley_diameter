#!/bin/bash
# Width 5, corrected grammar, mask 30: round 0 of the closing (seams against all functions), bad words, mean bounds.
H=/home/and-l; X=$H/w5g; D=$H/corr; L=$X/w5g30_r0.log
export SEAM_BLOCKS=1
echo "started $(date -u)" >> $L
$D/dump_reduce $X/dump_w5g30.txt $X/red_w5g30.txt 1 | tail -1 >> $L
SEAM_GW=1 SEAM_ANYTAG=1 SEG_T=5 OMP_NUM_THREADS=44 $D/seamtest8b $X/red_w5g30.txt $X/seam_w5g30_r0.txt 30 6 40 100000 1 > $X/seam_w5g30_r0.out 2>&1
echo "round 0: exit $? $(tail -1 $X/seam_w5g30_r0.out | cut -c1-200) $(date -u)" >> $L
( cd $D && python3 $D/cover_check4b.py $X/seam_w5g30_r0.txt 30 6 2 5 - $X/alive_w5g30.txt 2>&1 | grep -v '^    ' | head -4 | cut -c1-200 >> $L )
wc -l $X/alive_w5g30.txt >> $L
python3 $D/max_mean_g.py $X/alive_w5g30.txt | tail -1 >> $L
echo "finished $(date -u)" >> $L
