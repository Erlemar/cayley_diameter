#!/bin/bash
# Corrected stream, fixed tester, 16 letters: clean solver run at 3/4, Codex's verifier (memory capped), tight edges.
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/c16.log
cd $F
rm -f HH16_3_4.txt HH16_17_21.txt HH16_3_4.txt.cycle
E=993020811; V=297138945
echo "clean run started $(date -u); windows sha256 $(sha256sum cc16.txt | cut -c1-64)" >> $L
( ulimit -v 90000000; $C/mean 16 3 4 cc16.txt HH16.txt $E $V > mean16.out 2> mean16.err; echo "length 16: solver at 3/4 exit $? $(tail -1 mean16.out | cut -c1-200) $(date -u)" >> $L )
echo "potential sha256 $(sha256sum HH16.txt | cut -c1-64)" >> $L
$D/tight_cc cc16.txt HH16.txt 16 3 4 tt16.txt 2>&1 | tail -2 | sed 's/^/length 16 tight: /' >> $L
echo "tight survivors: $(wc -l < tt16.txt) windows; first: $(head -3 tt16.txt | tr '\n' ' ')" >> $L
( ulimit -v 88000000; python3 -B $C/verify_tight_ring_mean.py cc16.txt HH16.txt --length 16 --bound 3/4 --edges $E > verify16.out 2>&1; echo "length 16: verifier exit $? $(tail -1 verify16.out | cut -c1-250) $(date -u)" >> $L )
echo "finished $(date -u)" >> $L
