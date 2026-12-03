#!/bin/bash
# Third pass at 22 sites, PyPy: every placement without a certificate and without a finished third-pass verdict.
O=/home/and-l/corr/sixmark22; mkdir -p $O/out6
awk '{print $1, $2}' $O/list.txt | while read i m; do
  [ -f $O/cert/$i.json ] && continue
  grep -q "^NO" $O/out5/$i.out 2>/dev/null && continue
  echo "$i $m"
done > $O/survivors3.txt
echo "round 3b (PyPy) over $(wc -l < $O/survivors3.txt) placements, $(date -u)" >> $O/log.txt
cat $O/survivors3.txt | xargs -P 84 -L 1 sh -c '[ -f /home/and-l/corr/sixmark22/cert/$0.json ] || SIXMARK_ALLPERM=1 SIXMARK_FAST=1 SIXMARK_NC=200 SIXMARK_LIMIT=1000000 timeout 3600 pypy3 -I /home/and-l/corr/sixmark5.py 22 $1 3 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out6/$0.out 2>&1'
echo "round 3b finished $(date -u); certificates $(ls $O/cert | wc -l); round-3b runs $(ls $O/out6 | wc -l)" >> $O/log.txt
