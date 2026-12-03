#!/bin/bash
# Codex job: odd 21-site straight four plus one disjoint triple at four-displacement +8, +9, +10.
# Same driver directory and tables as the shift-seven run.  Each physical worker holds about 1.2 GB, so 20 workers
# per shift (60 in all) on the 94 GB machine.
C=/home/and-l/codex; W=$C/shift10/work; T=$C/twentyone_four_triples_and_histograms; L=$C/f4t_8910.log
cd $T
echo "started $(date -u)" >> $L
for S in 8 9 10; do
  ( python3 -B verify_twentyone_four_and_triple.py --shift $S --graphs $W --tables $W --output shift-$S --workers 20 > $C/f4t_s$S.out 2> $C/f4t_s$S.err
    echo "shift $S exit $? $(tail -1 $C/f4t_s$S.out | cut -c1-200) receipts $(ls $T/shift-$S 2>/dev/null | wc -l) $(date -u)" >> $L ) &
done
wait
echo "finished $(date -u)" >> $L
