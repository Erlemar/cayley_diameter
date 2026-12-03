#!/bin/bash
# All remaining 22-site placements from Codex's `cases 22`: one certificate search each (default family).
D=/home/and-l/codex/sixmark; O=/home/and-l/corr/sixmark22; mkdir -p $O/cert $O/out
( cd $D && python3 -B verify_claude_six_mark_cut.py cases 22 > $O/remaining22.jsonl 2> $O/cases.err )
echo "cases $(wc -l < $O/remaining22.jsonl) $(date -u)" >> $O/log.txt
python3 -I -c "
import json
for i, line in enumerate(open('$O/remaining22.jsonl', encoding='utf-8')):
    j = json.loads(line); print(i, ','.join(map(str, j['marks'])))
" > $O/list.txt
cat $O/list.txt | xargs -P 78 -L 1 sh -c '[ -f /home/and-l/corr/sixmark22/out/$0.out ] || timeout 900 python3 -I /home/and-l/corr/sixmark.py 22 $1 2 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out/$0.out 2>&1'
echo "finished $(date -u); certificates $(ls $O/cert | wc -l)" >> $O/log.txt
