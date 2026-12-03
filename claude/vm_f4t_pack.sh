#!/bin/bash
# Codex job (odd four plus one triple at shift 7): summary and pack of the receipts
C=/home/and-l/codex; T=$C/twentyone_four_triples_and_histograms
cat $C/f4t.log | cut -c1-300
echo "driver processes still running: $(pgrep -f '[v]erify_twentyone_four_and_triple' | wc -l)"
echo "receipt files: $(ls $T/shift-seven | wc -l); stdout lines: $(wc -l < $C/f4t_run.out)"
awk '{o+=$NF; t+=$(NF-1); v+=$(NF-2); m+=$(NF-3)} END {print "sum over stdout lines: masks", m, "visits", v, "terminals", t, "open", o}' $C/f4t_run.out
echo "error or traceback lines in stderr: $(grep -ci 'error\|traceback' $C/f4t_run.err)"
echo "--- one receipt"; head -8 $T/shift-seven/placement-7-4-10.txt | cut -c1-200
echo "--- receipts mentioning OPEN with a nonzero count:"; grep -il 'open' $T/shift-seven/* | head -3
( cd $C && tar cJf /home/and-l/f4t.tar.xz f4t.log f4t_run.out f4t_run.err twentyone_four_triples_and_histograms/shift-seven )
ls -la /home/and-l/f4t.tar.xz | cut -c20-70; sha256sum /home/and-l/f4t.tar.xz | cut -c1-64
