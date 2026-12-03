#!/bin/bash
# Run Codex's verifier on every certificate file not verified yet; one line per file in verify.log.
O=/home/and-l/corr/sixmark22; D=/home/and-l/codex/sixmark; mkdir -p $O/ver
ls $O/cert | sed 's/.json$//' | while read i; do [ -f $O/ver/$i.txt ] || echo $i; done > $O/toverify.txt
( cd $D && cat $O/toverify.txt | xargs -P 6 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $O/cert/{}.json > $O/ver/{}.txt 2>&1" )
echo "verify pass $(date -u): files $(ls $O/ver | wc -l), Verified lines $(cat $O/ver/*.txt | grep -c '^Verified universal cost'), other $(cat $O/ver/*.txt | grep -vc '^Verified universal cost')" >> $O/log.txt
