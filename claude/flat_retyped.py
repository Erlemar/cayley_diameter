"""Flat ring (1;1)^a (the alternating matching): upper bounds by the retyped lap route.
For every offset of lambda* and every number of laps p: the remainder y after p laps in the retyped typing, its exact
distance (tight3), and the total p a + d(y), against the budget floor((a^2+4)/3).
usage: flat_retyped.py a [maxoff=6] [nodes=2000000000]"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
import exact3
a = int(sys.argv[1]); MAXOFF = int(sys.argv[2]) if len(sys.argv) > 2 else 6
NODES = int(sys.argv[3]) if len(sys.argv) > 3 else 2000000000
b = a; n = 2 * a
w = [(1, 1)] * a
seq, disp = nsd["ring_disp"](w)
arr = [(x + disp[x]) % n for x in range(n)]
Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
budget = (a * b + 4) // 3
print("flat ring a = %d, n = %d, budget %d" % (a, n, budget), flush=True)
q = 0
first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)
best = None
for off in range(0, MAXOFF + 1):
    pr = Rpos[q]; pl = Lpos[(first + off) % b]
    typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
    lefts = [x for x in range(n) if typ[x] == "L"]
    for p in range(max(0, (b - 8) // 3), (b - 1) // 3 + 1):
        y = g["remainder"](n, arr, lefts, p)
        if y is None:
            continue
        L, d, word = exact3.exact3(y, maxnodes=NODES)
        tot = None if d is None else p * a + d
        print("  lambda* offset %d, laps %d: remainder L %d, d %s, total %s" % (off, p, L, d, tot), flush=True)
        if tot is not None and (best is None or tot < best):
            best = tot
print("best total %s against the budget %d" % (best, budget))
