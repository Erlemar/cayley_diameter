"""All tight rings (blocks allowed) with a right-movers and b left-movers: the thin remainder y_s for one s.
Counts rings where y_s does not exist, where d(y_s) > floor((s b + 4)/3), and the distribution of the margin.
usage: thin_all.py a b s [maxnodes] [limit]"""
import sys, itertools
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_remainder.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns2 = {}; exec(compile(src, "thin_remainder", "exec"), ns2)
ns = ns2["ns"]
a, b, s = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); maxnodes = int(sys.argv[4]) if len(sys.argv) > 4 else 200000000
limit = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]
rings = []
def rec(w, sg):
    if len(rings) >= limit:
        return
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
bound = (s * b + 4) // 3
none = 0; over = 0; lim = 0; margin = {}; worst = None
for w in rings:
    r = ns2["remainder"](list(w), s)
    if r is None:
        none += 1; continue
    L2, d2 = ns["exact"](r[0], maxnodes)
    if d2 is None:
        lim += 1; continue
    m = bound - d2
    margin[m] = margin.get(m, 0) + 1
    if m < 0:
        over += 1
        if worst is None or m < worst[0]:
            worst = (m, d2, L2, w)
print("a=%d b=%d s=%d: rings %d, no remainder %d, node limit %d, d(y_s) above floor((s b + 4)/3) = %d: %d" % (a, b, s, len(rings), none, lim, bound, over))
print("   margin (bound - d): " + "  ".join("%d: %d" % (k, margin[k]) for k in sorted(margin)))
if worst:
    print("   worst:", worst)
