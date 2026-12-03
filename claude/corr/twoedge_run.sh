#!/bin/bash
# Build and run the two-edge profile computation in 8 shards.
T=/home/and-l/corr/twoedge; mkdir -p $T/out
( cd $T && gunzip -kf paired_marked_gap_charts.txt.gz paired_marked_gap_residual.tsv.gz && g++ -O2 -std=c++17 -o twoedge_profiles twoedge_profiles.cpp ) 2> $T/build.err
seq 0 7 | nice -n 3 xargs -P 8 -I {} sh -c "$T/twoedge_profiles $T/paired_marked_gap_charts.txt $T/paired_marked_gap_residual.tsv {} 8 > $T/out/shard{}.tsv 2> $T/out/shard{}.err"
echo "done $(date -u): lines $(cat $T/out/shard*.tsv | wc -l)" >> $T/log.txt; cat $T/out/shard*.err >> $T/log.txt
