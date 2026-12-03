#!/bin/bash
# Codex's verifier on every residual 28-site certificate not verified yet, then a packed JSONL.
O=/home/and-l/corr/res28; C=/home/and-l/codex/sixmark; mkdir -p $O/ver
ls $O/cert | sed 's/.json$//' | while read i; do [ -f $O/ver/$i.txt ] || echo $i; done > $O/toverify.txt
( cd $C && cat $O/toverify.txt | xargs -P 6 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $O/cert/{}.json > $O/ver/{}.txt 2>&1" )
find $O/cert -name '*.json' | sort | xargs -n 2000 cat > $O/CLAUDE_six_mark_28_residual_certificates.jsonl
echo "verify pass $(date -u): files $(ls $O/ver | wc -l), by first words: $(find $O/ver -name '*.txt' | xargs -n 2000 cat | cut -c1-26 | sort | uniq -c | tr '\n' ';'); jsonl lines $(wc -l < $O/CLAUDE_six_mark_28_residual_certificates.jsonl) sha256 $(sha256sum $O/CLAUDE_six_mark_28_residual_certificates.jsonl | cut -c1-64)" >> $O/log.txt
