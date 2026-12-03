#!/bin/bash
# Corrected stream, fixed tester, 15 letters: exact bound 17/21.  Verifier, tight edges, and probes with longer windows
# on the extremal periodic word and on all short periods.
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/b1721.log
export SEAM_BLOCKS=1
cd $F
echo "started $(date -u)" >> $L
echo "potential 17/21 sha256 $(sha256sum HH15_17_21.txt | cut -c1-64); windows cc15.txt sha256 $(sha256sum cc15.txt | cut -c1-64)" >> $L
python3 -B $C/verify_tight_ring_mean.py cc15.txt HH15_17_21.txt --length 15 --bound 17/21 --edges 302194022 > verify15_17_21.out 2>&1; echo "verifier 17/21 exit $? $(tail -1 verify15_17_21.out | cut -c1-250) $(date -u)" >> $L
$D/tight_cc cc15.txt HH15_17_21.txt 15 17 21 tt15_17_21.txt 2>&1 | tail -2 | sed 's/^/tight 17\/21: /' >> $L
( python3 $D/probe_long.py fail_blk63c_r1.txt alive_blk63c.txt cc14.txt 63 4 400231310013535553531 20000 15 16 17 20 24 2>&1 | grep -v '^seams' | sed 's/^/probe word: /' >> $L ) &
( python3 $D/probe_long.py fail_blk63c_r1.txt alive_blk63c.txt cc14.txt 63 4 12413 100 12 14 15 17 20 2>&1 | grep '^word' | sed 's/^/probe 12413: /' >> $L ) &
( python3 $D/probe_periodic.py fail_blk63c_r1.txt alive_blk63c.txt 63 4 20 12 3 4 2>&1 | grep -v 'all-bad 0\|^seams' | sed 's/^/periodic at 20 letters: /' >> $L ) &
wait
echo "finished $(date -u)" >> $L
