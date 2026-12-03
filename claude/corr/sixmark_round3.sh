#!/bin/bash
# Third pass at 22 sites: every placement without a certificate, all arrangements of the marks, with the prefilter.
O=/home/and-l/corr/sixmark22; mkdir -p $O/out5
sleep 240      # let the last second-pass searches finish writing
awk '{print $1, $2}' $O/list.txt | while read i m; do [ -f $O/cert/$i.json ] || echo "$i $m"; done > $O/survivors2.txt
echo "round 3 (all arrangements, prefilter) over $(wc -l < $O/survivors2.txt) placements, $(date -u)" >> $O/log.txt
cat $O/survivors2.txt | xargs -P 84 -L 1 sh -c '[ -f /home/and-l/corr/sixmark22/out5/$0.out ] || SIXMARK_ALLPERM=1 SIXMARK_FAST=1 SIXMARK_NC=200 SIXMARK_LIMIT=1000000 timeout 3600 python3 -I /home/and-l/corr/sixmark5.py 22 $1 3 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out5/$0.out 2>&1'
echo "round 3 finished $(date -u); certificates $(ls $O/cert | wc -l); round-3 runs $(ls $O/out5 | wc -l)" >> $O/log.txt
