#!/bin/bash
# CL-21-5-10: pack receipts and logs; count open boards and terminals; hashes of the preserved dumps
C=/home/and-l/codex; D=/home/and-l/corr
cd $C/shift10
python3 -B central-five.py --help 2>&1 | grep -o '{[a-z,-]*}' | head -1
python3 -B central-five.py merge > $C/c5_merge.out 2> $C/c5_merge.err; echo "merge exit $?"; tail -4 $C/c5_merge.out | cut -c1-300; tail -2 $C/c5_merge.err | cut -c1-200
echo "receipts $(ls central-five-receipts | wc -l)"
grep -h -o '"open[a-z_]*": *\[[^]]*\]' central-five-receipts/*.json | cut -c1-60 | sort | uniq -c | head -5
grep -L '"open[a-z_]*": *\[\]' central-five-receipts/*.json | head -5
echo "run stdout lines $(wc -l < $C/c5_run.out), stderr bytes $(wc -c < $C/c5_run.err); error or traceback lines in stderr: $(grep -ci 'error\|traceback' $C/c5_run.err)"
head -2 $C/c5_run.out | cut -c1-200; tail -2 $C/c5_run.out | cut -c1-200
head -c 600 central-five-receipts/16-17.json; echo
( cd $C && tar cJf /home/and-l/cl21510.tar.xz c5.log c5_check.out c5_prepare.out c5_control.out c5_control.err c5_run.out c5_run.err c5_merge.out c5_merge.err shift10/central-five-receipts )
ls -la /home/and-l/cl21510.tar.xz | cut -c20-70; sha256sum /home/and-l/cl21510.tar.xz | cut -c1-64
cd $D && split -b 4500000 -a 1 red_blk63.txt.xz red_blk63.txt.xz.part && sha256sum red_blk63.txt.xz red_blk63.txt.xz.part* seam_blk63_r0.txt.xz alive_blk63.txt.xz | cut -c1-100
