#!/bin/bash
# Codex's 1,674 representatives at 30 sites: reuse certificates already found by the broad pass, then three passes.
O=/home/and-l/corr/rep30; B=/home/and-l/corr/res30; mkdir -p $O/cert $O/out $O/outB $O/outC
python3 -I - <<'PY'
import json, os
B="/home/and-l/corr/res30"; O="/home/and-l/corr/rep30"
idx={}
for l in open(B+"/list30.txt"):
    i,m=l.split(); idx[m]=i
n=0
for l in open(O+"/replist30.txt"):
    r,m=l.split(); f=B+"/cert/%s.json"%idx.get(m,"none")
    if os.path.exists(f): open(O+"/cert/%s.json"%r,"w").write(open(f).read()); n+=1
open(O+"/log.txt","a").write("reused from the broad pass: %d of 1674\n"%n)
PY
cat $O/replist30.txt | xargs -P 92 -L 1 sh -c '[ -f /home/and-l/corr/rep30/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_FAST=1 SIXMARK_NC=80 SIXMARK_LIMIT=600000 timeout 1500 pypy3 -I /home/and-l/corr/sixmark6.py 30 $1 3 /home/and-l/corr/rep30/cert/$0.json > /home/and-l/corr/rep30/out/$0.txt 2>&1'
echo "rep30 pass 1 done $(date -u): certificates $(ls $O/cert | wc -l) of 1674" >> $O/log.txt
cat $O/replist30.txt | xargs -P 92 -L 1 sh -c '[ -f /home/and-l/corr/rep30/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_ALLPERM=1 SIXMARK_NC=80 SIXMARK_LIMIT=600000 timeout 3600 pypy3 -I /home/and-l/corr/sixmark6.py 30 $1 3 /home/and-l/corr/rep30/cert/$0.json > /home/and-l/corr/rep30/outB/$0.txt 2>&1'
echo "rep30 pass 2 done $(date -u): certificates $(ls $O/cert | wc -l) of 1674" >> $O/log.txt
cat $O/replist30.txt | xargs -P 92 -L 1 sh -c '[ -f /home/and-l/corr/rep30/cert/$0.json ] || SIXMARK_SUBSETS=1 SIXMARK_ALLPERM=1 SIXMARK_NC=6000 SIXMARK_LIMIT=600000 timeout 21600 pypy3 -I /home/and-l/corr/sixmark6.py 30 $1 3 /home/and-l/corr/rep30/cert/$0.json > /home/and-l/corr/rep30/outC/$0.txt 2>&1'
echo "rep30 pass 3 done $(date -u): certificates $(ls $O/cert | wc -l) of 1674" >> $O/log.txt
