#!/bin/bash
# Codex job: odd 21-site straight four at displacement +7 with one disjoint triple, the 58 pending placements.
C=/home/and-l/codex; W=$C/shift10/work; L=$C/f4t.log
( cd $C && python3 -m zipfile -e f4t.zip . ); echo "extracted exit $? $(date -u)" >> $L
cd $C/twentyone_four_triples_and_histograms
echo "run started $(date -u)" >> $L
python3 -B verify_twentyone_four_and_triple.py --shift 7 --pending --graphs $W --tables $W --workers 14 --output shift-seven > $C/f4t_run.out 2> $C/f4t_run.err
echo "run exit $? $(tail -1 $C/f4t_run.out | cut -c1-300) $(date -u)" >> $L
