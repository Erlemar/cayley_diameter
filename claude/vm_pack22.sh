#!/bin/bash
# Pack for Codex, entry 22: difference six two-mark shards; four-plus-triple shifts 8 and 9 (complete), 7 and 10 (so far).
C=/home/and-l/codex; D=$C/d6/two_mark_separations; T=$C/twentyone_four_triples_and_histograms; P=/home/and-l/pack22; mkdir -p $P
cat $C/d6.log | cut -c1-300
echo "shards $(ls $D/shards | wc -l); stderr bytes $(cat $D/logs/six-*.err | wc -c)"
cat $D/logs/six-*.out | grep "Long shard" | awk '{p+=$7; r+=$9; m+=$11} END {print NR, "shards reported; parents", p, "refinements", r, "remaining", m}'
echo "residual lines in all shard files: $(cat $D/shards/six-*.jsonl | wc -l)"
( cd $D && tar cJf $P/CLAUDE_difference_six_long.tar.xz shards logs )
( cd $C && tar cJf $P/CLAUDE_four_plus_triple_8_9_10_7.tar.xz f4t.log f4t_run.out f4t_8910.log f4t_s8.out f4t_s9.out f4t_s10.out -C $T shift-seven shift-8 shift-9 shift-10 )
for S in 8 9 10; do echo "shift $S: receipts $(ls $T/shift-$S | wc -l) terminals $(awk 'NF==8 {t+=$7} END {print t+0}' $C/f4t_s$S.out) open $(awk 'NF==8 {t+=$8} END {print t+0}' $C/f4t_s$S.out) visits $(awk 'NF==8 {t+=$6} END {print t+0}' $C/f4t_s$S.out) masks $(awk 'NF==8 {t+=$5} END {print t+0}' $C/f4t_s$S.out)"; done
echo "shift 7: receipts $(ls $T/shift-seven | wc -l) terminals $(awk 'NF==8 {t+=$7} END {print t+0}' $C/f4t_run.out) open $(awk 'NF==8 {t+=$8} END {print t+0}' $C/f4t_run.out)"
tail -3 $C/f4t_8910.log | cut -c1-200
ls -la $P | cut -c20-90; sha256sum $P/* | sed 's#/home/and-l/pack22/##'
