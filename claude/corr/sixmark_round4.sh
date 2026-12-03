#!/bin/bash
# Fourth pass at 22 sites: every placement still without a certificate, all arrangements, NO prefilter, PyPy.
O=/home/and-l/corr/sixmark22; mkdir -p $O/out7
while ! grep -q "round 3b finished" $O/log.txt; do sleep 30; done
awk '{print $1, $2}' $O/list.txt | while read i m; do [ -f $O/cert/$i.json ] || echo "$i $m"; done > $O/survivors4.txt
echo "round 4 (all arrangements, no prefilter, PyPy) over $(wc -l < $O/survivors4.txt) placements, $(date -u)" >> $O/log.txt
cat $O/survivors4.txt | xargs -P 84 -L 1 sh -c '[ -f /home/and-l/corr/sixmark22/out7/$0.out ] || SIXMARK_ALLPERM=1 SIXMARK_NC=300 SIXMARK_LIMIT=2000000 timeout 7200 pypy3 -I /home/and-l/corr/sixmark5.py 22 $1 3 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out7/$0.out 2>&1'
echo "round 4 finished $(date -u); certificates $(ls $O/cert | wc -l); round-4 runs $(ls $O/out7 | wc -l)" >> $O/log.txt
