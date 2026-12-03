#!/bin/bash
# usage: sixmark_size.sh N    Census and cases from Codex's tool, then two passes of the certificate search, PyPy.
N=$1; D=/home/and-l/codex/sixmark; O=/home/and-l/corr/sixmark$N; mkdir -p $O/cert $O/outA $O/outB
( cd $D && python3 -B verify_claude_six_mark_cut.py census $N > $O/census.txt 2>&1; python3 -B verify_claude_six_mark_cut.py cases $N > $O/remaining.jsonl 2> $O/cases.err )
echo "census: $(cat $O/census.txt | tr '\n' ' ' | cut -c1-300)" >> $O/log.txt
echo "cases $(wc -l < $O/remaining.jsonl) $(date -u)" >> $O/log.txt
python3 -I -c "
import json
for i, line in enumerate(open('$O/remaining.jsonl', encoding='utf-8')):
    j = json.loads(line); print(i, ','.join(map(str, j['marks'])))
" > $O/list.txt
# pass A: wider subset family (fast); pass B: every arrangement, all candidate rows
cat $O/list.txt | xargs -P 88 -L 1 sh -c "SIXMARK_SUBSETS=1 SIXMARK_NC=200 SIXMARK_LIMIT=1000000 timeout 1800 pypy3 -I /home/and-l/corr/sixmark5.py $N \$1 3 $O/cert/\$0.json > $O/outA/\$0.out 2>&1"
echo "pass A finished $(date -u); certificates $(ls $O/cert | wc -l)" >> $O/log.txt
cat $O/list.txt | xargs -P 88 -L 1 sh -c "[ -f $O/cert/\$0.json ] || SIXMARK_ALLPERM=1 SIXMARK_NC=100000 SIXMARK_LIMIT=5000000 timeout 14400 pypy3 -I /home/and-l/corr/sixmark5.py $N \$1 5 $O/cert/\$0.json > $O/outB/\$0.out 2>&1"
echo "pass B finished $(date -u); certificates $(ls $O/cert | wc -l)" >> $O/log.txt
