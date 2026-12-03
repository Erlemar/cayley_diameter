"""Periodic words of the family "every gap is 1": for which numbers of periods does one genuine lap succeed?
Reads lapfam_dfa.txt (written by lapfam.exe).  For the word w (h-values) and each rotation, the state after k
periods is eventually periodic in k; the script finds preperiod and period and lists the k that are accepted from
some origin.     usage: periodic_check.py word [word ...]"""
import sys
lines = open("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/lapfam_dfa.txt", encoding="utf-8").read().split("\n")
nd = int(lines[0])
acc = []; trans = []
for i in range(1, nd + 1):
    v = [int(x) for x in lines[i].split()]
    acc.append(v[0]); trans.append(v[2:8])
LET = {"1": 1, "2": 4}
for w in sys.argv[1:]:
    p = len(w)
    good = {}       # k -> list of rotations accepted
    info = []
    for r in range(p):
        rot = w[r:] + w[:r]
        q = 0; seen = {}; seq = []
        k = 0
        while True:
            if q in seen or q < 0:
                break
            seen[q] = k
            seq.append(q)
            for c in rot:
                if q >= 0:
                    q = trans[q][LET[c]]
            k += 1
        pre = seen.get(q, k) if q >= 0 else k
        per = k - pre if q >= 0 else 0
        # states after k periods: seq[k] for k < len(seq); then periodic
        accs = [acc[s] if s >= 0 else 0 for s in seq]
        info.append((rot, pre, per, accs))
    # accepted k: for k = 1.. up to the largest preperiod + lcm-ish range
    maxk = max(i[1] + max(i[2], 1) for i in info) * 2 + 4
    line = []
    for k in range(1, maxk + 1):
        okr = []
        for rot, pre, per, accs in info:
            if k < len(accs):
                a_ = accs[k]
            elif per > 0:
                a_ = accs[pre + (k - pre) % per]
            else:
                a_ = 0
            if a_:
                okr.append(rot)
        line.append((k, len(okr)))
    print("word %s (period %d): preperiod/period of the state sequence per rotation: %s" % (w, p, [(i[1], i[2]) for i in info]))
    print("   number of periods k -> rotations accepted: " + " ".join("%d:%d" % t for t in line))
