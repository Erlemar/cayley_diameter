#!/bin/bash
# Sample of second-pass failures with larger limits (slack 5, 400 candidate rows, 3 million nodes per search).
O=/home/and-l/corr/sixmark22; mkdir -p $O/out3 $O/cert3
grep -l "^NO" $O/out2/*.out | head -${1:-14} | while read f; do i=$(basename $f .out); echo "$i $(awk -v i=$i '$1==i {print $2}' $O/list.txt)"; done > $O/sample3.txt
cat $O/sample3.txt | xargs -P 14 -L 1 sh -c 'SIXMARK_SUBSETS=1 SIXMARK_NC=400 SIXMARK_LIMIT=3000000 timeout 3000 python3 -I /home/and-l/corr/sixmark3.py 22 $1 5 /home/and-l/corr/sixmark22/cert3/$0.json > /home/and-l/corr/sixmark22/out3/$0.out 2>&1'
echo "sample3 done $(date -u): tried $(wc -l < $O/sample3.txt), certificates $(ls $O/cert3 | wc -l)" >> $O/log.txt
