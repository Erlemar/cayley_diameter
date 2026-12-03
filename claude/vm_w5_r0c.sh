#!/bin/bash
# Width 5, corrected grammar: round 0 again for masks 30 and 62 with the FIXED seam tester seamtest8c.
# Waits for the width-four round 0 rerun (vm_fix_r0) to finish, then uses the whole machine.
H=/home/and-l; X=$H/w5g; D=$H/corr; L=$X/w5_r0c.log
export SEAM_BLOCKS=1
while pgrep -f "[v]m_fix_r0_u.sh" > /dev/null; do sleep 60; done
echo "started $(date -u)" >> $L
for A in 30 62; do
  SEAM_GW=1 SEAM_ANYTAG=1 SEG_T=5 OMP_NUM_THREADS=90 $D/seamtest8c $X/red_w5g$A.txt $X/seam_w5g${A}_r0c.txt $A 6 40 100000 1 > $X/seam_w5g${A}_r0c.out 2>&1
  echo "mask $A round 0 fixed: exit $? $(tail -1 $X/seam_w5g${A}_r0c.out | cut -c1-200) $(date -u)" >> $L
  ( cd $D && python3 $D/cover_check4b.py $X/seam_w5g${A}_r0c.txt $A 6 2 5 - $X/alive_w5g${A}c.txt 2>&1 | grep -v '^    ' | head -4 | cut -c1-200 >> $L )
  python3 $D/max_mean_g.py $X/alive_w5g${A}c.txt | tail -1 >> $L
  echo "mask $A: old bad words $(wc -l < $X/alive_w5g$A.txt), new $(wc -l < $X/alive_w5g${A}c.txt)" >> $L
done
echo "finished $(date -u)" >> $L
