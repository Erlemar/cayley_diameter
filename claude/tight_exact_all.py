"""Exact distance of ALL tight rings (blocks allowed) with a right-movers and b left-movers, up to rotation.
usage: tight_exact_all.py a b [maxnodes]"""
import sys, subprocess, itertools
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
a, b = int(sys.argv[1]), int(sys.argv[2]); maxnodes = int(sys.argv[3]) if len(sys.argv) > 3 else 200000000
letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]
rings = []
def rec(w, sg):
    if len(w) == a:
        if sg == b and ns["tight"](w[-1], w[0]):
            t = tuple(w)
            if min(t[i:] + t[:i] for i in range(a)) == t:
                rings.append(t)
        return
    for c in letters:
        if sg + c[1] > b or sg + c[1] + 2 * (a - len(w) - 1) < b:
            continue
        if w and not ns["tight"](w[-1], c):
            continue
        w.append(c); rec(w, sg + c[1]); w.pop()
rec([], 0)
n = a + b; X = n * n // 4; D = (X + 4) // 3; delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
hist = {}; worst = None; viol = 0; lim = 0
for w in rings:
    arr = ns["build"](list(w)); e = sum(h for h, g in w)
    L, d = ns["exact"](arr, maxnodes)
    if d is None:
        lim += 1; continue
    Wst = 3 * d - L
    hist[Wst] = hist.get(Wst, 0) + 1
    if Wst > e + delta:
        viol += 1
    if worst is None or Wst - e > worst[0]:
        worst = (Wst - e, Wst, e, w)
print("a=%d b=%d n=%d D=%d: tight rings up to rotation %d, node limits %d, above the budget e+delta: %d" % (a, b, n, D, len(rings), lim, viol))
print("   W: count  " + "  ".join("%d: %d" % (k, hist[k]) for k in sorted(hist)))
print("   largest W - e:", worst)
