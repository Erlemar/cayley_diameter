#!/bin/bash
# Inflate all 22-site certificates to 28 sites, compare with Codex's `cases 28`, verify with Codex's tool.
D=/home/and-l/codex/sixmark; O=/home/and-l/corr/inf28; mkdir -p $O/ver
pypy3 -I /home/and-l/corr/sixmark_inflate_all.py /home/and-l/corr/sixpack/CLAUDE_six_mark_22_certificates.jsonl $O/cert28.jsonl $O/table28.tsv > $O/inflate.out 2>&1
echo "inflate done $(date -u): $(tail -3 $O/inflate.out | tr '\n' ' ' | cut -c1-400)" >> $O/log.txt
( cd $D && python3 -B verify_claude_six_mark_cut.py census 28 > $O/census28.txt 2>&1; python3 -B verify_claude_six_mark_cut.py cases 28 > $O/cases28.jsonl 2> $O/cases28.err )
echo "census 28: $(cat $O/census28.txt | tr '\n' ' ' | cut -c1-300)" >> $O/log.txt
python3 -I - <<'EOF' >> /home/and-l/corr/inf28/log.txt
import json, collections
O = "/home/and-l/corr/inf28"
cases = {}
for l in open(O + "/cases28.jsonl", encoding="utf-8"):
    j = json.loads(l); cases[tuple(j["marks"])] = j.get("h")
tab = {}
for l in open(O + "/table28.tsv", encoding="utf-8"):
    if l.startswith("marks"): continue
    p = l.rstrip("\n").split("\t"); tab[tuple(map(int, p[0].split(",")))] = (int(p[1]), int(p[2]), int(p[5]))
c = collections.Counter(); ex = collections.Counter()
for m, h in cases.items():
    if m not in tab: c[(h, "not reached by any inflation")] += 1
    elif tab[m][0] <= tab[m][1]: c[(h, "certified by inflation")] += 1; ex[tab[m][2]] += 1
    else: c[(h, "reached, best lift over budget")] += 1
print("cases 28: %d placements; %s" % (len(cases), sorted(c.items())))
print("extra cost of the certifying lift: %s" % sorted(ex.items()))
print("inflated placements outside cases 28 (already covered by Codex's tests): %d" % sum(1 for m in tab if m not in cases))
EOF
# split the inflated certificates and verify those that belong to cases 28
python3 -I - <<'EOF'
import json
O = "/home/and-l/corr/inf28"
cases = set(tuple(json.loads(l)["marks"]) for l in open(O + "/cases28.jsonl", encoding="utf-8"))
k = 0
for l in open(O + "/cert28.jsonl", encoding="utf-8"):
    j = json.loads(l)
    if tuple(j["marks"]) in cases:
        open(O + "/ver/c%d.json" % k, "w", encoding="utf-8").write(json.dumps({x: j[x] for x in ("n", "marks", "source_word", "target_word")}) + "\n"); k += 1
print(k)
EOF
( cd $D && ls $O/ver | grep '^c.*json$' | sed 's/.json$//' | xargs -P 6 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $O/ver/{}.json > $O/ver/{}.txt 2>&1" )
echo "verify done $(date -u): files $(ls $O/ver | grep -c txt), by first words: $(find $O/ver -name '*.txt' | xargs -n 2000 cat | cut -c1-26 | sort | uniq -c | tr '\n' ';')" >> $O/log.txt
