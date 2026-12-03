#!/bin/bash
# All 16 pilot representatives at 22 sites: find a certificate, then check it with Codex's verifier.
D=/home/and-l/codex/sixmark; O=/home/and-l/corr/sixmark_pilot; mkdir -p $O; rm -f $O/*.json $O/*.out
python3 -I -c "
import json
for i, line in enumerate(open('$D/pilot22.jsonl', encoding='utf-8')):
    print(i, ','.join(map(str, json.loads(line)['marks'])))
" > $O/list.txt
cat $O/list.txt | xargs -P 16 -L 1 sh -c 'python3 -I /home/and-l/corr/sixmark.py 22 $1 2 /home/and-l/corr/sixmark_pilot/cert_$0.json > /home/and-l/corr/sixmark_pilot/run_$0.out 2>&1'
cd $D
for i in $(seq 0 15); do
  if [ -f $O/cert_$i.json ]; then
    v=$(python3 -B -W error verify_claude_six_mark_cut.py verify $O/cert_$i.json 2>&1 | tail -1 | cut -c1-80)
  else v="no certificate"; fi
  echo "$i | $(sed -n "$((i+1))p" $O/list.txt | cut -d" " -f2) | $(grep "^certificate\|^NO" $O/run_$i.out | cut -c1-70) | $v"
done
echo ALLDONE
