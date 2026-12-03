#!/bin/bash
# Second runner for the unique +10 job: all tasks that have no output file yet, 50 at a time.
C=/home/and-l/codex; U=$C/u10/odd_strict_and_even_triple_proofs; B=$C/u10/BUILD; L=$C/u10.log
cd $U
TODO=$(for I in $(seq 0 152); do [ $I = 144 ] && continue; [ -e $C/u10/run-$I.out ] || echo $I; done)
echo "second runner started $(date -u); tasks $(echo $TODO | wc -w)" >> $L
echo $TODO | tr ' ' '\n' | xargs -P 50 -I {} sh -c "ulimit -v 6000000; python3 -B verify_twentyone_unique_triple_ten.py --work $B --run {} > $C/u10/run-{}.out 2> $C/u10/run-{}.err; echo \$? > $C/u10/run-{}.status"
echo "second runner finished $(date -u); status files $(ls $C/u10/run-*.status | wc -l)" >> $L
