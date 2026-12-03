#!/bin/bash
# Inflate the 24-site certificates held so far to 30 sites, compare with Codex's `cases 30`, verify with its tool.
# usage: sixmark_inflate_run30.sh TAG   (TAG distinguishes reruns, e.g. a, b)
T=$1; D=/home/and-l/codex/sixmark; S=/home/and-l/corr/sixmark24; O=/home/and-l/corr/inf30; mkdir -p $O/ver$T
find $S/cert -name '*.json' | xargs -n 2000 cat > $O/cert24_$T.jsonl
echo "[$T] 24-site certificate lines $(wc -l < $O/cert24_$T.jsonl) $(date -u)" >> $O/log.txt
pypy3 -I /home/and-l/corr/sixmark_inflate_all.py $O/cert24_$T.jsonl $O/cert30_$T.jsonl $O/table30_$T.tsv > $O/inflate_$T.out 2>&1
echo "[$T] inflate done $(date -u): $(tail -3 $O/inflate_$T.out | tr '\n' ' ' | cut -c1-400)" >> $O/log.txt
if [ ! -s $O/cases30.jsonl ]; then ( cd $D && python3 -B verify_claude_six_mark_cut.py census 30 > $O/census30.txt 2>&1; python3 -B verify_claude_six_mark_cut.py cases 30 > $O/cases30.jsonl 2> $O/cases30.err ); fi
echo "[$T] census 30: $(cat $O/census30.txt | tr '\n' ' ' | cut -c1-300)" >> $O/log.txt
TAG=$T python3 -I - <<'EOF' >> /home/and-l/corr/inf30/log.txt
import json, collections, os
T = os.environ["TAG"]; O = "/home/and-l/corr/inf30"
cases = {}
for l in open(O + "/cases30.jsonl", encoding="utf-8"):
    j = json.loads(l); cases[tuple(j["marks"])] = j.get("h")
tab = {}
for l in open(O + "/table30_%s.tsv" % T, encoding="utf-8"):
    if l.startswith("marks"): continue
    p = l.rstrip("\n").split("\t"); tab[tuple(map(int, p[0].split(",")))] = (int(p[1]), int(p[2]), int(p[5]))
c = collections.Counter(); ex = collections.Counter(); ov = collections.Counter()
for m, h in cases.items():
    if m not in tab: c[(h, "not reached")] += 1
    elif tab[m][0] <= tab[m][1]: c[(h, "certified by inflation")] += 1; ex[tab[m][2]] += 1
    else: c[(h, "reached, over budget")] += 1; ov[(tab[m][0] - tab[m][1], tab[m][2])] += 1
print("[%s] cases 30: %d placements; %s" % (T, len(cases), sorted(c.items())))
print("[%s] extra of certifying lifts %s; over budget (excess, extra) %s; outside cases 30: %d" % (T, sorted(ex.items()), sorted(ov.items()), sum(1 for m in tab if m not in cases)))
k = 0
for l in open(O + "/cert30_%s.jsonl" % T, encoding="utf-8"):
    j = json.loads(l)
    if tuple(j["marks"]) in cases:
        open(O + "/ver%s/c%d.json" % (T, k), "w", encoding="utf-8").write(json.dumps({x: j[x] for x in ("n", "marks", "source_word", "target_word")}) + "\n"); k += 1
EOF
( cd $D && ls $O/ver$T | grep '^c.*json$' | sed 's/.json$//' | xargs -P 6 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $O/ver$T/{}.json > $O/ver$T/{}.txt 2>&1" )
echo "[$T] verify done $(date -u): files $(ls $O/ver$T | grep -c txt), by first words: $(find $O/ver$T -name '*.txt' | xargs -n 2000 cat | cut -c1-26 | sort | uniq -c | tr '\n' ';')" >> $O/log.txt
