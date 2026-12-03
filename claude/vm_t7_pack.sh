#!/bin/bash
# CL-21-3-7: pack receipts, logs and the merge summary
C=/home/and-l/codex
( cd $C && tar czf /home/and-l/cl2137.tgz t7.log t7_merge.out t7_merge.err t7_prepare.out t7_control.out t7_control.err $(ls t7_mirror-*.out t7_mirror-*.err) shift10/triple7-receipts )
ls -la /home/and-l/cl2137.tgz | cut -c20-80
sha256sum /home/and-l/cl2137.tgz
cat $C/t7_merge.out
echo "stderr bytes of the jobs: $(cat $C/t7_mirror-*.err | wc -c); files with error or traceback: $(grep -il 'error\|traceback' $C/t7_mirror-*.err | wc -l)"
echo "job outputs: $(ls $C/t7_mirror-*.out | wc -l)"
tail -1 $C/t7_mirror-14-14.out | cut -c1-200
grep -h -o '"open_boards": *\[[^]]*\]' $C/shift10/triple7-receipts/*.json | sort | uniq -c | head -3
