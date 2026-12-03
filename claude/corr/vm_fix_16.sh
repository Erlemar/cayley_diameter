#!/bin/bash
# Corrected stream, fixed tester: cover at 16 letters from the 15-letter list, then Codex's solver at 3/4.
# If the solver finds a positive cycle, it is saved; the log shows it.
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/c16.log
cd $F
echo "started $(date -u)" >> $L
( ulimit -v 88000000; $D/cover15 cc15.txt 15 seamtab_c.txt seamfail_c.txt cc16.txt 2>&1 | tail -2 | sed 's/^/compiled 16: /' >> $L )
[ -s cc16.txt ] || { echo "no 16-letter list" >> $L; exit 1; }
E=$(wc -l < cc16.txt)
V=$(cut -c1-15 cc16.txt | sort -u -S 30G -T $F > pre16.txt; cut -c2-16 cc16.txt | sort -u -S 30G -T $F | sort -m -u - pre16.txt | wc -l); rm -f pre16.txt
echo "length 16: windows $E vertices $V $(date -u)" >> $L
for b in "3 4" "17 21"; do set -- $b
  ( ulimit -v 88000000; $C/mean 16 $1 $2 cc16.txt HH16_$1_$2.txt $E $V > mean16_$1_$2.out 2> mean16_$1_$2.err; echo "length 16: solver at $1/$2 exit $? $(tail -1 mean16_$1_$2.out | cut -c1-200) $(tail -1 mean16_$1_$2.err | cut -c1-100) $(date -u)" >> $L )
done
[ -f HH16_3_4.txt.cycle ] && { echo "cycle at 3/4, first letters: $(cut -c1 HH16_3_4.txt.cycle | tr -d '\n' | cut -c1-200)" >> $L; }
echo "finished $(date -u)" >> $L
