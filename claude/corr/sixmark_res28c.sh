#!/bin/bash
# Third pass at 28 on the classes still open: all candidate rows, long timeout.
O=/home/and-l/corr/res28; mkdir -p $O/outC
grep -w -F -f $O/open_idx.txt $O/list28.txt | awk 'NR==FNR{a[$1];next} ($1 in a)' $O/open_idx.txt - | nice -n 2 xargs -P 46 -L 1 sh -c '[ -f /home/and-l/corr/res28/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_ALLPERM=1 SIXMARK_NC=4000 SIXMARK_LIMIT=600000 timeout 14400 pypy3 -I /home/and-l/corr/sixmark6.py 28 $1 3 /home/and-l/corr/res28/cert/$0.json > /home/and-l/corr/res28/outC/$0.txt 2>&1'
echo "res28 third pass done $(date -u): certificates $(ls $O/cert | wc -l) of 5447" >> $O/log.txt
