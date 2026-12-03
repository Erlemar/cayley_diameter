#!/bin/bash
# Fifth pass: the placements still open at 22 sites, all arrangements, no prefilter, slack 5, every candidate row
# inside the counting bound (up to 100,000), 5 million nodes per search.  Then verify everything with Codex's tool.
O=/home/and-l/corr/sixmark22; mkdir -p $O/out8
awk '{print $1, $2}' $O/list.txt | while read i m; do [ -f $O/cert/$i.json ] || echo "$i $m"; done > $O/survivors5.txt
echo "round 5 over $(wc -l < $O/survivors5.txt) placements, $(date -u)" >> $O/log.txt
cat $O/survivors5.txt | xargs -P 57 -L 1 sh -c 'SIXMARK_ALLPERM=1 SIXMARK_NC=100000 SIXMARK_LIMIT=5000000 timeout 21600 pypy3 -I /home/and-l/corr/sixmark5.py 22 $1 5 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out8/$0.out 2>&1'
echo "round 5 finished $(date -u); certificates $(ls $O/cert | wc -l)" >> $O/log.txt
