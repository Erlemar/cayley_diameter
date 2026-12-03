#!/bin/bash
# usage: sixmark_verify_size.sh N    Codex's verifier on every certificate of size N not verified yet.
N=$1; O=/home/and-l/corr/sixmark$N; D=/home/and-l/codex/sixmark; mkdir -p $O/ver
ls $O/cert | sed 's/.json$//' | while read i; do [ -f $O/ver/$i.txt ] || echo $i; done > $O/toverify.txt
( cd $D && cat $O/toverify.txt | xargs -P 6 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $O/cert/{}.json > $O/ver/{}.txt 2>&1" )
echo "verify pass $(date -u): files $(ls $O/ver | wc -l), by first words: $(find $O/ver -name '*.txt' | xargs -n 2000 cat | cut -c1-26 | sort | uniq -c | tr '\n' ';')" >> $O/log.txt
