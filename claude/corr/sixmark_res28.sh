#!/bin/bash
# Direct search at 28 sites on Codex's 5,447 residual orbit representatives (fast filtered pass).
O=/home/and-l/corr/res28; mkdir -p $O/cert $O/out
cat $O/list28.txt | nice -n 5 xargs -P 30 -L 1 sh -c '[ -f /home/and-l/corr/res28/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_FAST=1 SIXMARK_NC=80 SIXMARK_LIMIT=600000 timeout 1500 pypy3 -I /home/and-l/corr/sixmark6.py 28 $1 3 /home/and-l/corr/res28/cert/$0.json > /home/and-l/corr/res28/out/$0.txt 2>&1'
echo "res28 fast pass done $(date -u): certificates $(ls $O/cert | wc -l) of 5447" >> $O/log.txt
