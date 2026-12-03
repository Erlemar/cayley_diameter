#!/bin/bash
# The six 24-site placements without a certificate: more slack per word and a larger node limit.
O=/home/and-l/corr/sixmark24; mkdir -p $O/outC
for i in 29360 29363 29381 30081 32511 50587; do grep -w "^$i" $O/list.txt; done | xargs -P 6 -L 1 sh -c "[ -f $O/cert/\$0.json ] || SIXMARK_ALLPERM=1 SIXMARK_NC=100000 SIXMARK_LIMIT=60000000 timeout 20000 pypy3 -I /home/and-l/corr/sixmark5.py 24 \$1 9 $O/cert/\$0.json > $O/outC/\$0.out 2>&1"
echo "six24 pass finished $(date -u); certificates $(ls $O/cert | wc -l)" >> $O/log.txt
