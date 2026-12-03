#!/bin/bash
# Direct fast pass at 30 sites on the placements of cases 30 that inflation from 24 leaves open (tag c).
O=/home/and-l/corr/res30; mkdir -p $O/cert $O/out
python3 -I -c "
import json
for l in open('/home/and-l/corr/inf30/CLAUDE_six_mark_30_open_after_inflation_c.jsonl'):
    j=json.loads(l); print(j['case_index'], ','.join(map(str,j['marks'])))
" > $O/list30.txt
cat $O/list30.txt | xargs -P 92 -L 1 sh -c '[ -f /home/and-l/corr/res30/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_FAST=1 SIXMARK_NC=80 SIXMARK_LIMIT=600000 timeout 1500 pypy3 -I /home/and-l/corr/sixmark6.py 30 $1 3 /home/and-l/corr/res30/cert/$0.json > /home/and-l/corr/res30/out/$0.txt 2>&1'
echo "res30 fast pass done $(date -u): certificates $(ls $O/cert | wc -l) of $(wc -l < $O/list30.txt)" >> $O/log.txt
