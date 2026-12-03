#!/bin/bash
# Codex job: even 21-site boards with a unique straight triple at +10; 153 tasks.
C=/home/and-l/codex; U=$C/u10/odd_strict_and_even_triple_proofs; G=$C/shift10/work; B=$C/u10/BUILD; L=$C/u10.log
cd $U
( sha256sum -c MANIFEST.sha256 > $C/u10/manifest_check.txt 2>&1; echo "manifest exit $? $(date -u)" >> $L )
python3 -B verify_twentyone_unique_triple_ten.py --list > $C/u10/list.out 2> $C/u10/list.err; echo "list exit $? lines $(wc -l < $C/u10/list.out)" >> $L
python3 -B verify_twentyone_unique_triple_ten.py --prepare $B --tables $G --graphs $G > $C/u10/prepare.out 2> $C/u10/prepare.err; echo "prepare exit $? $(date -u)" >> $L
python3 -B verify_twentyone_unique_triple_ten.py --work $B --run 144 > $C/u10/cal144.out 2> $C/u10/cal144.err; echo "calibration 144 exit $? $(date -u) $(tail -1 $C/u10/cal144.out | cut -c1-200)" >> $L
echo "run started $(date -u)" >> $L
seq 0 152 | grep -vx 144 | xargs -P ${NPAR:-15} -I {} sh -c "ulimit -v 6000000; python3 -B verify_twentyone_unique_triple_ten.py --work $B --run {} > $C/u10/run-{}.out 2> $C/u10/run-{}.err; echo \$? > $C/u10/run-{}.status"
echo "run finished $(date -u); status files $(ls $C/u10/run-*.status | wc -l)" >> $L
