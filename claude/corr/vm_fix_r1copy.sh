#!/bin/bash
# On w4dfd: when the round 1 reading and reduction (vm_fix_r1.sh) end, copy the reduced dump to w4dfc and set the marker.
X=/home/and-l/fixr1; L=$X/fix_r1.log
while pgrep -f "[f]ixr1/vm_fix_r1.sh" > /dev/null; do sleep 60; done
[ -f $X/red_blk63c_r1.txt ] || { echo "no reduced dump, nothing copied" >> $L; exit 1; }
scp -q -o StrictHostKeyChecking=no $X/red_blk63c_r1.txt and-l@10.128.0.52:/home/and-l/corr/fix/red_blk63c_r1.txt && ssh -o StrictHostKeyChecking=no and-l@10.128.0.52 "touch /home/and-l/corr/fix/red_ready"
echo "copied to w4dfc exit $? $(date -u)" >> $L
