#!/bin/bash
# Corrected stream, fixed tester, 16 letters: Codex's solver at 3/4 and 17/21 on cc16.txt.
# Windows 993,020,811 and vertices 297,138,945 are the counts printed by cover15 (states = vertices after peeling).
H=/home/and-l; D=$H/corr; F=$D/fix; C=$H/codex/shift10; L=$F/c16.log
cd $F
rm -f pre16.txt sort*
E=993020811; V=297138945
echo "solver started, windows $E vertices $V $(date -u)" >> $L
for b in "3 4" "17 21"; do set -- $b
  ( ulimit -v 90000000; $C/mean 16 $1 $2 cc16.txt HH16_$1_$2.txt $E $V > mean16_$1_$2.out 2> mean16_$1_$2.err; echo "length 16: solver at $1/$2 exit $? $(tail -1 mean16_$1_$2.out | cut -c1-200) $(tail -1 mean16_$1_$2.err | cut -c1-100) $(date -u)" >> $L )
  [ -f HH16_$1_$2.txt.cycle ] && { echo "cycle at $1/$2, letters: $(cut -c1 HH16_$1_$2.txt.cycle | tr -d '\n' | cut -c1-300)" >> $L; break; }
done
echo "finished $(date -u)" >> $L
