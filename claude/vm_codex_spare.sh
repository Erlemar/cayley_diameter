#!/bin/bash
# Two spare-capacity jobs from Codex (2026-11-29): (a) population difference four, the 32 long cyclic lists;
# (b) 21 sites, low relative travel: winding-five and balanced-sixteen.
C=/home/and-l/codex; W=$C/shift10/work; L=$C/spare.log
mkdir -p $C/d4 $C/rt
( cd $C/d4 && python3 -m zipfile -e $C/d4.zip . ); ( cd $C/rt && python3 -m zipfile -e $C/rt.zip . )
echo "extracted $(date -u); d4: $(find $C/d4 -name 'verify_tight_ring_difference_four_jobs.py' | head -1); rt: $(find $C/rt -name 'verify_relative_travel_extension.py' | head -1)" >> $L
D4=$(dirname $(find $C/d4 -name 'verify_tight_ring_difference_four_jobs.py' | head -1))
RT=$(dirname $(find $C/rt -name 'verify_relative_travel_extension.py' | head -1))
( cd $D4
  python3 -B verify_tight_ring_difference_four_jobs.py receipts --part long --pilot > $C/d4_pilot.out 2> $C/d4_pilot.err; echo "d4 pilot exit $? $(tail -1 $C/d4_pilot.out | cut -c1-250) $(date -u)" >> $L
  python3 -B verify_tight_ring_difference_four_jobs.py receipts --part long --workers 40 > $C/d4_long.out 2> $C/d4_long.err; echo "d4 long exit $? $(tail -1 $C/d4_long.out | cut -c1-250) $(date -u)" >> $L
  python3 -B verify_tight_ring_difference_four_jobs.py receipts --part long --audit-only > $C/d4_audit.out 2> $C/d4_audit.err; echo "d4 audit exit $? $(tail -2 $C/d4_audit.out | tr '\n' ' ' | cut -c1-400) $(date -u)" >> $L ) &
( cd $RT
  python3 -B verify_relative_travel_extension.py winding-five winding-five-output --graphs $W --tables $W --workers 20 > $C/rt_w5.out 2> $C/rt_w5.err; echo "rt winding-five exit $? $(tail -1 $C/rt_w5.out | cut -c1-300) $(date -u)" >> $L ) &
( cd $RT
  python3 -B verify_relative_travel_extension.py balanced-sixteen balanced-sixteen-output --graphs $W --tables $W --workers 20 > $C/rt_b16.out 2> $C/rt_b16.err; echo "rt balanced-sixteen exit $? $(tail -1 $C/rt_b16.out | cut -c1-300) $(date -u)" >> $L ) &
wait
echo "finished $(date -u)" >> $L
