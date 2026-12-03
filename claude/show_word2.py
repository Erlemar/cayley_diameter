"""Optimal word of a ring from tight2.exe, replayed with token names.  Names: R<i> / l<j> by the minimal typing of the
ring in position order; a token that the word carries the other way round is marked with *.
usage: show_word2.py ringspec [maxnodes]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
spec = sys.argv[1]; maxnodes = sys.argv[2] if len(sys.argv) > 2 else "300000000"
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(g for h, g in w); n = a + b
arr = ns["build"](w)
T = 0
while True:
    out = subprocess.run([W + "tight2.exe", "one", str(n), str(T), ",".join(map(str, arr)), maxnodes], capture_output=True, text=True).stdout
    head = out.splitlines()[0].split(); vals = dict(x.split("=") for x in head if "=" in x); T = int(vals["T"]); L = int(vals["L"])
    if "FOUND" in out:
        break
    T += 2
line = [l for l in out.splitlines() if l.startswith("FOUND")][0]
moves = line.split(":")[1].split()
print("ring", spec, "n", n, "L", L, "d", len(moves), "W", 3 * len(moves) - L)
# total displacement of each token under the word
tokat = list(range(n)); total = [0] * n
for mv in moves:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    ts = [tokat[p] for p in ps]
    if right:
        total[ts[0]] += 3
        for t in ts[1:]:
            total[t] -= 1
        tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[1], ts[2], ts[3], ts[0]
    else:
        total[ts[3]] -= 3
        for t in ts[:3]:
            total[t] += 1
        tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[3], ts[0], ts[1], ts[2]
e = [(arr[p] - p) % n for p in range(n)]
K = sum(e) // n
order = sorted(range(n), key=lambda p: -e[p])
mind = list(e)
for p in order[:K]:
    mind[p] -= n
name = [None] * n; ri = 0; li = 0; hs = {}
for p in range(n):
    if mind[p] > 0:
        name[p] = "R%d" % ri; ri += 1
    else:
        name[p] = "l%d" % li; li += 1
    if mind[p] != total[p]:
        name[p] += "*"
print("tokens carried the other way:", [(name[p], mind[p], total[p]) for p in range(n) if mind[p] != total[p]])
tok = list(range(n))
print("       " + " ".join(name[t] for t in tok))
cnt = {}
for mv in moves:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        j = tok[ps[0]]; oth = [tok[ps[i]] for i in (1, 2, 3)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = oth[0], oth[1], oth[2], j
    else:
        j = tok[ps[3]]; oth = [tok[ps[i]] for i in (0, 1, 2)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = j, oth[0], oth[1], oth[2]
    cnt[name[j]] = cnt.get(name[j], 0) + 1
    print("%-6s %s   %s %s over %s" % (mv, " ".join(name[t] for t in tok), name[j], "right" if right else "left", " ".join(name[t] for t in oth)))
print("jumps made by each token:", " ".join("%s:%d" % (k, v) for k, v in sorted(cnt.items(), key=lambda kv: (kv[0][0], int(kv[0][1:].rstrip("*"))))))
