#!/bin/bash
# After Codex's finding (stale triple exclusions at the seam/function junction in seamtest8b.cpp, lines 185-186):
# (1) targeted old/new comparison on the seams Codex named, against the round 1 functions;
# (2) full round 0 again with the fixed tester seamtest8c, then bad words and mean bounds.
H=/home/and-l; D=$H/corr; F=$D/fix; mkdir -p $F; L=$F/fix.log
export SEAM_BLOCKS=1
g++ -O2 -fopenmp -o $D/seamtest8c $D/seamtest8c.cpp 2> $F/build.err || { echo "build failed" >> $L; exit 1; }
echo "started $(date -u)" >> $L
( for V in b c; do
    SEAM_ONLY=311130,30230102,311245,30014411 SEAM_FAILLIST=$F/t_fail_$V.txt SEAM_FACTORS=$D/alive_blk63.txt SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=6 $D/seamtest8$V $D/red_blk63_r1.txt $F/t_seam_$V.txt 63 6 40 100000 0 > $F/t_seam_$V.out 2>&1
    echo "targeted, tester 8$V: exit $? $(tail -1 $F/t_seam_$V.out | cut -c1-160) $(date -u)" >> $L
  done
  echo "targeted rows that differ (old | new):" >> $L
  paste -d'|' $F/t_seam_b.txt $F/t_seam_c.txt | awk -F'|' '$1 != $2' | cut -c1-200 >> $L
  echo "targeted rows in all: $(wc -l < $F/t_seam_c.txt)" >> $L ) &
SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=84 $D/seamtest8c $D/red_blk63.txt $F/seam_blk63_r0c.txt 63 6 40 100000 1 > $F/seam_blk63_r0c.out 2>&1
echo "round 0 fixed: exit $? $(tail -1 $F/seam_blk63_r0c.out | cut -c1-200) $(date -u)" >> $L
( cd $D && python3 $D/cover_check4b.py $F/seam_blk63_r0c.txt 63 6 2 4 - $F/alive_blk63c.txt 2>&1 | grep -v '^    ' | head -4 | cut -c1-200 >> $L )
wc -l $F/alive_blk63c.txt >> $L
python3 $D/max_mean_g.py $F/alive_blk63c.txt | tail -1 >> $L
echo "old bad words: $(wc -l < $D/alive_blk63.txt); new: $(wc -l < $F/alive_blk63c.txt); in new but not old: $(sort $D/alive_blk63.txt > $F/a_old.txt; sort $F/alive_blk63c.txt | comm -13 $F/a_old.txt - | wc -l); in old but not new: $(sort $F/alive_blk63c.txt | comm -23 $F/a_old.txt - | wc -l)" >> $L
wait
echo "finished $(date -u)" >> $L
