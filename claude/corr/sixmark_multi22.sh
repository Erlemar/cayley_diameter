#!/bin/bash
# Several certificates per 22-site placement (up to 12, different common rows), then inflate all of them to 28
# and compare with Codex's cases 28; verify the newly certified placements; then resume the 24-site pass.
O=/home/and-l/corr/sixmark22; M=$O/multi; I=/home/and-l/corr/inf28; D=/home/and-l/codex/sixmark; mkdir -p $M $I/ver2
cat $O/list.txt | xargs -P 90 -L 1 sh -c 'SIXMARK_SUBSETS=1 SIXMARK_MULTI=12 SIXMARK_NC=150 SIXMARK_LIMIT=400000 timeout 1200 pypy3 -I /home/and-l/corr/sixmark6.py 22 $1 3 /home/and-l/corr/sixmark22/multi/$0.jsonl > /dev/null 2>&1'
find $M -name '*.jsonl' | xargs -n 2000 cat > $I/multi22.jsonl
cat /home/and-l/corr/sixpack/CLAUDE_six_mark_22_certificates.jsonl >> $I/multi22.jsonl
echo "multi22 done $(date -u): certificate lines $(wc -l < $I/multi22.jsonl), placements with a multi file $(ls $M | wc -l)" >> $I/log.txt
pypy3 -I /home/and-l/corr/sixmark_inflate_all.py $I/multi22.jsonl $I/cert28m.jsonl $I/table28m.tsv > $I/inflate_m.out 2>&1
echo "inflate (multi) done $(date -u): $(tail -3 $I/inflate_m.out | tr '\n' ' ' | cut -c1-400)" >> $I/log.txt
python3 -I - <<'EOF' >> /home/and-l/corr/inf28/log.txt
import json, collections
O = "/home/and-l/corr/inf28"
cases = {}
for l in open(O + "/cases28.jsonl", encoding="utf-8"):
    j = json.loads(l); cases[tuple(j["marks"])] = j.get("h")
def load(f):
    t = {}
    for l in open(f, encoding="utf-8"):
        if l.startswith("marks"): continue
        p = l.rstrip("\n").split("\t"); t[tuple(map(int, p[0].split(",")))] = (int(p[1]), int(p[2]))
    return t
old = load(O + "/table28.tsv"); new = load(O + "/table28m.tsv")
c = collections.Counter()
for m, h in cases.items():
    a = "old ok" if (m in old and old[m][0] <= old[m][1]) else ("old over" if m in old else "old none")
    b = "new ok" if (m in new and new[m][0] <= new[m][1]) else ("new over" if m in new else "new none")
    c[(a, b)] += 1
print("with several certificates per parent: %s" % sorted(c.items()))
k = 0
for l in open(O + "/cert28m.jsonl", encoding="utf-8"):
    j = json.loads(l); m = tuple(j["marks"])
    if m in cases and not (m in old and old[m][0] <= old[m][1]):
        open(O + "/ver2/c%d.json" % k, "w", encoding="utf-8").write(json.dumps({x: j[x] for x in ("n", "marks", "source_word", "target_word")}) + "\n"); k += 1
print("newly certified placements written for verification: %d" % k)
EOF
( cd $D && ls $I/ver2 | grep '^c.*json$' | sed 's/.json$//' | xargs -P 8 -I {} sh -c "python3 -B -W error verify_claude_six_mark_cut.py verify $I/ver2/{}.json > $I/ver2/{}.txt 2>&1" )
echo "verify (multi) done $(date -u): files $(ls $I/ver2 | grep -c txt), by first words: $(find $I/ver2 -name '*.txt' | xargs -n 2000 cat | cut -c1-26 | sort | uniq -c | tr '\n' ';')" >> $I/log.txt
nohup bash /home/and-l/corr/sixmark_size_b_u.sh 24 > /dev/null 2>&1 &
