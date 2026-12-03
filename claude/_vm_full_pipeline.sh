#!/bin/bash
# Unattended closing stage for all six letters at width 4, on the cloud machine.  Started 2026-11-24.
# 1. wait for the checked search K2x; 2. reduce its dump; 3. seams that pass for every function, in batches by the
# letter of the retyped right-mover; 4. bad windows on closed walks; 5. failing contexts of the seams inside these
# windows; 6. covering check with contexts (12 letters) and the range of the mean of g.
H=/home/and-l; D=$H/p26; LOG=$D/pipeline.log
exec >> $LOG 2>&1
echo "pipeline started $(date -u)"
while ! grep -q '^exit' $D/K2x.out; do sleep 60; done
grep 'verification\|RESULT' $D/K2x.out | tail -3
grep -q 'RESULT: closed' $D/K2x.out || { echo "the search did not close"; exit 1; }
$H/dump_reduce $D/dump_K2x.txt $D/dump_K2x_red.txt 1
for M in 2 16 4 32 1 8; do
  SEAM_RHO=$M SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=30 $H/seamtest8f $D/dump_K2x_red.txt $D/seam_r0_rho$M.txt 63 6 40 100000 1 > $D/seam_r0_rho$M.out 2>&1
  echo "batch $M: $(tail -1 $D/seam_r0_rho$M.out) $(date -u)"
done
cat $D/seam_r0_rho*.txt > $D/seam_r0.txt
python3 $H/cover_check4.py $D/seam_r0.txt 63 6 2 4 - $D/alive_0.txt 2>&1 | grep -v '^    ' | cut -c1-200 | head -8
wc -l $D/alive_0.txt
python3 $H/max_mean_g.py $D/alive_0.txt | tail -1
SEAM_FAILLIST=$D/fail_r0.txt SEAM_FACTORS=$D/alive_0.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=30 $H/seamtest8f $D/dump_K2x_red.txt $D/seam_r0_all.txt 63 6 40 100000 0 > $D/seam_r0_all.out 2>&1
echo "failing contexts: $(tail -1 $D/seam_r0_all.out) $(date -u)"
python3 $H/cover_ctx.py $D/fail_r0.txt $D/alive_0.txt 63 4 12 $D/c12.txt 2>&1 | head -4 | cut -c1-250
python3 $H/max_mean_g.py $D/c12.txt | tail -1
echo "pipeline finished $(date -u)"
