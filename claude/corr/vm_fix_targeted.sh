#!/bin/bash
# Targeted comparison after the junction fix: the seams Codex named, fixed tester against the round 1 functions;
# the old numbers are the rows of the archived ledger seam_blk63_r1.txt (tester 8b).
H=/home/and-l; D=$H/corr; F=$D/fix; L=$F/targeted.log
export SEAM_BLOCKS=1
echo "started $(date -u)" >> $L
SEAM_ONLY=311130,30230102,311245,30014411 SEAM_FAILLIST=$F/t_fail_c.txt SEAM_FACTORS=$D/alive_blk63.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=8 $D/seamtest8c $D/red_blk63_r1.txt $F/t_seam_c.txt 63 6 40 100000 0 > $F/t_seam_c.out 2>&1
echo "fixed tester: exit $? $(head -1 $F/t_seam_c.out | cut -c1-100) $(date -u)" >> $L
echo "format: ga hq gq letters off K tag wide : tested passed failed undecided first-failing-context" >> $L
while read -r line; do key=$(echo "$line" | cut -d: -f1); old=$(grep -F "$key:" $D/seam_blk63_r1.txt | head -1)
  echo "OLD $old" >> $L; echo "NEW $line" >> $L; done < $F/t_seam_c.txt
echo "finished $(date -u)" >> $L
