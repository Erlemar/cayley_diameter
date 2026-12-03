#!/bin/bash
# Second pass at 28 on the residual representatives: wait for the fast pass, then the full arrangement family.
O=/home/and-l/corr/res28; mkdir -p $O/outB
while ! grep -q "fast pass done" $O/log.txt 2>/dev/null; do sleep 30; done
cat $O/list28.txt | nice -n 5 xargs -P 30 -L 1 sh -c '[ -f /home/and-l/corr/res28/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_ALLPERM=1 SIXMARK_NC=80 SIXMARK_LIMIT=600000 timeout 2400 pypy3 -I /home/and-l/corr/sixmark6.py 28 $1 3 /home/and-l/corr/res28/cert/$0.json > /home/and-l/corr/res28/outB/$0.txt 2>&1'
echo "res28 full pass done $(date -u): certificates $(ls $O/cert | wc -l) of 5447" >> $O/log.txt
