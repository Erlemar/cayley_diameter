#!/bin/bash
# Codex job: difference six, four then five wider ordinary intervals; 256 round-robin shards each.
C=/home/and-l/codex; W=$C/d6w; L=$C/d6w.log
mkdir -p $W && ( cd $W && python3 -m zipfile -e $C/d6w.zip . )
cd $W
( sha256sum -c MANIFEST.sha256 > manifest_check.txt 2>&1; echo "manifest exit $?" >> $L )
c++ -O3 -std=c++17 verify_tight_ring_two_surplus_gaps.cpp -o gaps >> $L 2>&1; echo "compile exit $? $(date -u)" >> $L
for T in 4 5; do
  mkdir -p s$T
  for I in $(seq 0 255); do awk -v i=$I '(NR-1) % 256 == i' jobs-$T.txt > s$T/shard-$T-$I.txt; done
  echo "t=$T jobs $(wc -l < jobs-$T.txt) started $(date -u)" >> $L
  seq 0 255 | xargs -P 40 -I {} sh -c "ulimit -v 4000000; ./gaps prices.txt s$T/shard-$T-{}.txt 0 0 > s$T/receipt-$T-{}.txt 2> s$T/stderr-$T-{}.txt; echo \$? > s$T/status-$T-{}.txt"
  echo "t=$T finished $(date -u); statuses: $(cat s$T/status-$T-*.txt | sort | uniq -c | tr '\n' ' ')" >> $L
done
