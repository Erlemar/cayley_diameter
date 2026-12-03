#!/bin/bash
# Codex job: last two-mark gap classes (d,t) = (5,4) (5,5) (5,6) (6,6) (6,7); 512 round-robin shards each.
# (5,7) and (6,8) skipped on Codex's 17:11 UTC amendment.
C=/home/and-l/codex; W=$C/d6x; L=$C/d6x.log
mkdir -p $W && ( cd $W && python3 -m zipfile -e $C/d6x.zip . )
cd $W
( sha256sum -c MANIFEST.sha256 > manifest_check.txt 2>&1; echo "manifest exit $?" >> $L )
c++ -O3 -std=c++17 verify_tight_ring_two_surplus_gaps.cpp -o gaps >> $L 2>&1; echo "compile exit $? $(date -u)" >> $L
for K in 5-4 5-5 5-6 6-6 6-7; do
  mkdir -p s$K
  awk -v d=s$K -v k=$K '{f = d "/shard-" k "-" ((NR-1) % 512) ".txt"; print > f}' jobs-$K.txt
  for I in $(seq 0 511); do [ -f s$K/shard-$K-$I.txt ] || : > s$K/shard-$K-$I.txt; done
  echo "class $K jobs $(wc -l < jobs-$K.txt) started $(date -u)" >> $L
  seq 0 511 | xargs -P 70 -I {} sh -c "ulimit -v 8000000; ./gaps prices.txt s$K/shard-$K-{}.txt 0 0 > s$K/receipt-$K-{}.txt 2> s$K/stderr-$K-{}.txt; echo \$? > s$K/status-$K-{}.txt"
  echo "class $K finished $(date -u); statuses: $(cat s$K/status-$K-*.txt | sort | uniq -c | tr '\n' ' '); Open $(cat s$K/receipt-$K-*.txt | grep -c '^Open'); Family $(cat s$K/receipt-$K-*.txt | grep -c '^Family'); stderr bytes $(cat s$K/stderr-$K-*.txt | wc -c)" >> $L
  tar cJf $C/CLAUDE_two_mark_$K.tar.xz s$K
done
echo "ALL DONE $(date -u)" >> $L
