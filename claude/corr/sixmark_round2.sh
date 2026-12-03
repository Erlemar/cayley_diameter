#!/bin/bash
# Second pass over the 22-site placements without a certificate: wider family, slack 3.
# usage: sixmark_round2.sh [max cases, default all]
O=/home/and-l/corr/sixmark22; mkdir -p $O/out2
awk '{print $1, $2}' $O/list.txt | while read i m; do [ -f $O/cert/$i.json ] || echo "$i $m"; done > $O/survivors1.txt
echo "round 2 over $(wc -l < $O/survivors1.txt) survivors, limit ${1:-all}, $(date -u)" >> $O/log.txt
( if [ -n "$1" ]; then shuf -n $1 --random-source=<(yes) $O/survivors1.txt; else cat $O/survivors1.txt; fi ) | xargs -P 78 -L 1 sh -c '[ -f /home/and-l/corr/sixmark22/out2/$0.out ] || SIXMARK_SUBSETS=1 timeout 1800 python3 -I /home/and-l/corr/sixmark.py 22 $1 3 /home/and-l/corr/sixmark22/cert/$0.json > /home/and-l/corr/sixmark22/out2/$0.out 2>&1'
echo "round 2 finished $(date -u); certificates $(ls $O/cert | wc -l); round-2 runs $(ls $O/out2 | wc -l)" >> $O/log.txt
