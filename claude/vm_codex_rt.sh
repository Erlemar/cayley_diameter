#!/bin/bash
# Codex spare-capacity job (b): 21 sites, low relative travel, winding-five and balanced-sixteen.
# Graphs come from the complete four-plus-triple archive (full.zip, restored from four parts).
C=/home/and-l/codex; W=$C/shift10/work; L=$C/spare.log
mkdir -p $C/full && ( cd $C/full && python3 -m zipfile -e $C/full.zip . )
G=$(dirname $(find $C/full -name 'priority-edges37*' | head -1))
echo "graphs directory: $G; files: $(ls $G | tr '\n' ' ' | cut -c1-300)" >> $L
RT=$C/rt/low_relative_travel
( cd $RT; python3 -B verify_relative_travel_extension.py winding-five winding-five-output --graphs $G --tables $W --workers 24 > $C/rt_w5.out 2> $C/rt_w5.err; echo "rt winding-five exit $? $(tail -1 $C/rt_w5.out | cut -c1-300) $(date -u)" >> $L ) &
( cd $RT; python3 -B verify_relative_travel_extension.py balanced-sixteen balanced-sixteen-output --graphs $G --tables $W --workers 24 > $C/rt_b16.out 2> $C/rt_b16.err; echo "rt balanced-sixteen exit $? $(tail -1 $C/rt_b16.out | cut -c1-300) $(date -u)" >> $L ) &
wait
echo "rt finished $(date -u)" >> $L
