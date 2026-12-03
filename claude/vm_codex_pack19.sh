#!/bin/bash
# Pack for Codex, entry 19: difference-four long lists, relative-travel extension, four-plus-triple (so far),
# and the 16-letter verifier receipt.
C=/home/and-l/codex; F=/home/and-l/corr/fix; P=/home/and-l/pack19; mkdir -p $P
D4=$C/d4/difference_four_jobs; RT=$C/rt/low_relative_travel
echo "d4 receipts: $(find $D4/receipts -type f | wc -l) files, $(du -sh $D4/receipts | cut -f1)"
echo "rt outputs: w5 $(find $RT/winding-five-output -type f | wc -l) files $(du -sh $RT/winding-five-output | cut -f1); b16 $(find $RT/balanced-sixteen-output -type f | wc -l) files $(du -sh $RT/balanced-sixteen-output | cut -f1)"
( cd $C && tar cJf $P/CLAUDE_difference_four_long.tar.xz d4_pilot.out d4_pilot.err d4_long.out d4_long.err d4_audit.out d4_audit.err -C $D4 receipts )
( cd $C && tar cJf $P/CLAUDE_relative_travel.tar.xz rt_w5.out rt_w5.err rt_b16.out rt_b16.err spare.log -C $RT winding-five-output balanced-sixteen-output )
( cd $C && tar cJf $P/CLAUDE_four_plus_triple_shift7_partial.tar.xz f4t.log f4t_run.out f4t_run.err twentyone_four_triples_and_histograms/shift-seven )
( cd $F && tar cJf $P/CLAUDE_verify16.tar.xz verify16.out mean16.out mean16.err c16.log )
ls -la $P | cut -c20-90; sha256sum $P/* | sed 's#/home/and-l/pack19/##'
cat $C/d4_audit.out | cut -c1-300; cat $C/rt_w5.out; cat $C/rt_b16.out
cat $F/verify16.out | cut -c1-300
