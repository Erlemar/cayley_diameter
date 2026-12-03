#!/bin/bash
# Codex spare-capacity job: population difference six, two marks, both gaps at least six: 256 shards.
C=/home/and-l/codex; L=$C/d6.log
mkdir -p $C/d6 && ( cd $C/d6 && python3 -m zipfile -e $C/d6.zip . )
D6=$(dirname $(find $C/d6 -name 'verify_tight_ring_middle_two_marks.py' | head -1))
echo "extracted $(date -u); dir $D6; jobs sha256 $(sha256sum $D6/jobs/two-six-long.jsonl | cut -c1-64); lines $(wc -l < $D6/jobs/two-six-long.jsonl)" >> $L
cd $D6; mkdir -p shards logs
echo "run started $(date -u)" >> $L
seq 0 255 | xargs -P 30 -I {} sh -c "python3 -B verify_tight_ring_middle_two_marks.py --difference 6 --long-shard {} 256 --write-shard shards/six-{}.jsonl > logs/six-{}.out 2> logs/six-{}.err"
echo "run exit $? shards written $(ls shards | wc -l) $(date -u)" >> $L
