#!/bin/bash
# exact certificate: the bad 12-letter windows for seams with at most 4 following rows have cycle mean at most 25/24 < 13/12
H=/home/and-l; D=$H/p30; M=$H/codex/shift10; LOG=$D/short12.log; N=12; C=$D/k4c12_a63.txt
E=$(wc -l < $C); echo "k4 windows $E sha256 $(sha256sum $C | cut -c1-64)" >> $LOG
V=$(cut -c1-11 $C | sort -u > $D/preK.txt; cut -c2-12 $C | sort -u | sort -m -u - $D/preK.txt | wc -l); rm -f $D/preK.txt; echo "k4 vertices $V" >> $LOG
$M/mean $N 25 24 $C $D/Hk4.txt $E $V > $D/meank4.out 2> $D/meank4.err; echo "k4 solver exit $? $(tail -2 $D/meank4.out | tr '\n' ' ' | cut -c1-300)" >> $LOG
echo "k4 potential sha256 $(sha256sum $D/Hk4.txt | cut -c1-64)" >> $LOG
python3 -B $M/verify_tight_ring_mean.py $C $D/Hk4.txt --length $N --bound 25/24 --edges $E > $D/verifyk4.out 2>&1; echo "k4 verifier exit $? $(tail -2 $D/verifyk4.out | tr '\n' ' ' | cut -c1-300) $(date -u)" >> $LOG
