#!/bin/bash
# CL-21-3-7: the 54 heavy jobs on w4dfc, 16 at a time, then the merge
C=/home/and-l/codex; L=$C/t7.log
cd $C/shift10
python3 -B triple7.py prepare > $C/t7_prepare.out 2> $C/t7_prepare.err; echo "prepare exit $? $(date -u)" >> $L
python3 -B triple7.py control > $C/t7_control.out 2> $C/t7_control.err; echo "control exit $? $(tail -1 $C/t7_control.out | cut -c1-200) $(date -u)" >> $L
echo "run started $(date -u)" >> $L
tr -s ' \n' '\n' < triple7-heavy.txt | grep . | xargs -P 16 -I {} sh -c "python3 -B triple7.py run --job {} > $C/t7_{}.out 2> $C/t7_{}.err"
echo "run exit $? $(date -u)" >> $L
python3 -B triple7.py merge > $C/t7_merge.out 2> $C/t7_merge.err; echo "merge exit $? $(tr '\n' ' ' < $C/t7_merge.out | cut -c1-400) $(date -u)" >> $L
