"""Random tight rings: the thin remainder y_s for one s against the bound floor((s b + 4)/3).
usage: thin_sample.py a b s count seed [maxnodes]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_remainder.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns2 = {}; exec(compile(src, "thin_remainder", "exec"), ns2)
ns = ns2["ns"]
a, b, s, count, seed = (int(x) for x in sys.argv[1:6]); maxnodes = int(sys.argv[6]) if len(sys.argv) > 6 else 200000000
rng = random.Random(seed); bound = (s * b + 4) // 3
none = 0; over = 0; lim = 0; margin = {}; worst = None; tot = 0
for it in range(count):
    w = ns["random_ring"](a, b, rng); tot += 1
    r = ns2["remainder"](w, s)
    if r is None:
        none += 1; continue
    L2, d2 = ns["exact"](r[0], maxnodes)
    if d2 is None:
        lim += 1; continue
    m = bound - d2
    margin[m] = margin.get(m, 0) + 1
    if worst is None or m < worst[0]:
        worst = (m, d2, L2, "".join("%d%d " % (h, g) for h, g in w))
    if m < 0:
        over += 1
print("a=%d b=%d s=%d: rings %d, no remainder %d, node limit %d, d(y_s) above floor((s b + 4)/3) = %d: %d" % (a, b, s, tot, none, lim, bound, over))
print("   margin (bound - d): " + "  ".join("%d: %d" % (k, margin[k]) for k in sorted(margin)))
print("   least margin:", worst)
