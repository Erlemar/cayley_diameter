#!/bin/bash
# CL-21-5-10: odd central five at displacement 10, the 114 cloud jobs, on w4dfc. Also the deficit check on c14.
C=/home/and-l/codex; L=$C/c5.log
( cd $C && python3 -m zipfile -e c5.zip . && python3 -m zipfile -e c5src.zip . ); echo "extracted exit $? $(date -u)" >> $L
cd $C/shift10
python3 -B central-five.py check   > $C/c5_check.out   2> $C/c5_check.err;   echo "check exit $? $(tail -1 $C/c5_check.out | cut -c1-300)" >> $L
python3 -B central-five.py prepare > $C/c5_prepare.out 2> $C/c5_prepare.err; echo "prepare exit $? $(tail -1 $C/c5_prepare.out | cut -c1-300)" >> $L
python3 -B central-five.py control > $C/c5_control.out 2> $C/c5_control.err; echo "control exit $? $(tail -1 $C/c5_control.out | cut -c1-300) $(date -u)" >> $L
echo "jobs in the cloud list: $(wc -w < central-five-cloud.txt); run started $(date -u)" >> $L
python3 -B central-five.py run --workers 24 --job $(cat central-five-cloud.txt) > $C/c5_run.out 2> $C/c5_run.err
echo "run exit $? $(tail -1 $C/c5_run.out | cut -c1-300) $(date -u)" >> $L
