#!/bin/bash
# Pack of the corrected (fixed tester) round 1: ledger, tables, small potentials, logs, the 17/21 cycle.
H=/home/and-l; D=$H/corr; F=$D/fix; P=$F/pack; mkdir -p $P
cd $F
xz -T 16 -6 -k -c seamfail_c.txt > $P/CLAUDE_seamfail_c.txt.xz
xz -9 -k -c seamtab_c.txt > $P/CLAUDE_seamtab_c.txt.xz
xz -9 -k -c seam_blk63c_r1.txt > $P/CLAUDE_seam_blk63c_r1.txt.xz
xz -T 8 -9 -k -c HH12.txt > $P/CLAUDE_HH12c.txt.xz
tar cJf $P/CLAUDE_fix_logs.tar.xz fix.log targeted.log cmp.log fix_r1seam.log b1721.log c16.log HH15.txt.cycle mean12.out mean14.out mean15.out mean15_17_21.out mean16.out verify12.out verify14.out verify15_17_21.out tt12.txt tt14.txt tt15_17_21.txt seam_blk63c_r1.out -C $D vm_fix_r0.sh vm_fix_r1seam.sh vm_fix_1721.sh vm_fix_16c.sh mk_seamtab.py cover15.cpp tight_cc.cpp 2>/dev/null
( cd $P && split -b 4500000 -a 1 CLAUDE_seamfail_c.txt.xz CLAUDE_seamfail_c.txt.xz.part )
ls -la $P | cut -c20-90
sha256sum $P/* | sed 's#/home/and-l/corr/fix/pack/##'
sha256sum seamfail_c.txt seamtab_c.txt seam_blk63c_r1.txt fail_blk63c_r1.txt HH12.txt HH14.txt cc16.txt HH16.txt | cut -c1-100
for N in 11 12 13 14 15; do echo "cc$N sorted $(sort -S 30G cc$N.txt | sha256sum | cut -c1-64)"; done
