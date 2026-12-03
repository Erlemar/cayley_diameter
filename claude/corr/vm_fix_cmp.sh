#!/bin/bash
# Corrected round 0: comparison with the old list and with Codex's conservative list, both directions, first
# witnesses; compression of the corrected ledger and list for the archive.
H=/home/and-l; D=$H/corr; F=$D/fix; L=$F/cmp.log
cd $F
python3 -m zipfile -e codex_cons.zip .
xz -d -k -c round_zero_conservative/conservative_ten_letter_windows.txt.xz > cons.txt
cat round_zero_conservative/README.md | cut -c1-300 | head -40 > cons_readme_head.txt
sort -u cons.txt > cons_s.txt; sort -u alive_blk63c.txt > new_s.txt; sort -u $D/alive_blk63.txt > old_s.txt
echo "started $(date -u)" > $L
echo "lines: old $(wc -l < old_s.txt), new $(wc -l < new_s.txt), conservative $(wc -l < cons_s.txt); word length in conservative file: $(head -1 cons_s.txt | tr -d '\n' | wc -c)" >> $L
echo "new minus old: $(comm -23 new_s.txt old_s.txt | wc -l), first $(comm -23 new_s.txt old_s.txt | head -1)" >> $L
echo "old minus new: $(comm -13 new_s.txt old_s.txt | wc -l), first $(comm -13 new_s.txt old_s.txt | head -1)" >> $L
echo "new minus conservative: $(comm -23 new_s.txt cons_s.txt | wc -l), first $(comm -23 new_s.txt cons_s.txt | head -1)" >> $L
echo "conservative minus new: $(comm -13 new_s.txt cons_s.txt | wc -l), first $(comm -13 new_s.txt cons_s.txt | head -1)" >> $L
echo "old minus conservative: $(comm -23 old_s.txt cons_s.txt | wc -l), first $(comm -23 old_s.txt cons_s.txt | head -1)" >> $L
echo "ledger rows that differ between the old and the corrected round 0: $(paste -d'|' $D/seam_blk63_r0.txt seam_blk63_r0c.txt | awk -F'|' '$1 != $2' | wc -l) of $(wc -l < seam_blk63_r0c.txt)" >> $L
paste -d'|' $D/seam_blk63_r0.txt seam_blk63_r0c.txt | awk -F'|' '$1 != $2' | head -3 | cut -c1-200 >> $L
xz -T 8 -9 -k -f seam_blk63_r0c.txt; xz -9 -k -f alive_blk63c.txt
sha256sum seam_blk63_r0c.txt alive_blk63c.txt seam_blk63_r0c.txt.xz alive_blk63c.txt.xz | cut -c1-110 >> $L
ls -la seam_blk63_r0c.txt.xz alive_blk63c.txt.xz | cut -c20-80 >> $L
echo "finished $(date -u)" >> $L
