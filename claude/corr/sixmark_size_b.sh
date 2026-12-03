#!/bin/bash
# usage: sixmark_size_b.sh N   Passes B1 (every arrangement, prefilter) and B2 (no prefilter) on placements
# without a certificate.
N=$1; O=/home/and-l/corr/sixmark$N; mkdir -p $O/outB1 $O/outB2
cat $O/list.txt | xargs -P 88 -L 1 sh -c "[ -f $O/cert/\$0.json ] || SIXMARK_ALLPERM=1 SIXMARK_FAST=1 SIXMARK_NC=300 SIXMARK_LIMIT=2000000 timeout 3600 pypy3 -I /home/and-l/corr/sixmark5.py $N \$1 4 $O/cert/\$0.json > $O/outB1/\$0.out 2>&1"
echo "pass B1 finished \$(date -u); certificates \$(ls $O/cert | wc -l)" >> $O/log.txt
cat $O/list.txt | xargs -P 88 -L 1 sh -c "[ -f $O/cert/\$0.json ] || SIXMARK_ALLPERM=1 SIXMARK_NC=100000 SIXMARK_LIMIT=5000000 timeout 28800 pypy3 -I /home/and-l/corr/sixmark5.py $N \$1 5 $O/cert/\$0.json > $O/outB2/\$0.out 2>&1"
echo "pass B2 finished \$(date -u); certificates \$(ls $O/cert | wc -l)" >> $O/log.txt
