#!/bin/bash
# a = 12 short boundary: covering with contexts at 12 letters using only seams with at most 4 following rows
# (pivot + 4 rows + 2 guards + 4 context letters + the letter before the pivot = 12 letters = one period)
H=/home/and-l; D=$H/p30; LOG=$D/short12.log
sed 's/GUARD = 2; MAXK = 6/GUARD = 2; MAXK = int(os.environ.get("COVER_MAXK", "6"))/; s/^import sys, collections$/import sys, collections, os/' $H/cover_ctx.py > $H/cover_ctx_k.py
grep -c COVER_MAXK $H/cover_ctx_k.py >> $LOG
echo "started $(date -u)" >> $LOG
for K in 4 5; do
  COVER_MAXK=$K python3 $H/cover_ctx_k.py $D/fail_a63_r1.txt $D/alive_a63.txt 63 4 12 $D/k${K}c12_a63.txt 2>&1 | head -2 | cut -c1-200 >> $LOG
  python3 $H/max_mean_g.py $D/k${K}c12_a63.txt | tail -1 >> $LOG
  echo "maxK $K done $(date -u)" >> $LOG
done
