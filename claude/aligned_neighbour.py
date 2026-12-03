"""Laps in an ALIGNED neighbouring typing.  For a tight ring of type (m, m) with m = 1 mod 3: typings T' with
m + 1 right-typed and m - 1 left-typed tokens (one right-mover retyped left, two left-movers retyped right) that
contain a right-typed position followed by three left-typed ones.  p = (m - 4)/3 laps cost p (m + 1); the
remainder y' has to be sorted in at most m + 1 moves to reach (m^2 - 1)/3 = D - 1.
For m = 2 mod 3 the mirror typing is used through the mirror ring (not done here).
usage: aligned_neighbour.py ringspec [maxdist=4] [p]      (ringspec: letters h g, e.g. 11,11,21,...  or  11x7)"""
import sys, itertools
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns3 = g["ns3"]
spec = sys.argv[1]; maxdist = int(sys.argv[2]) if len(sys.argv) > 2 else 4
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(x[1] for x in w); n = a + b
seq, disp = nsd["ring_disp"](w)
arr = [(q + disp[q]) % n for q in range(n)]
Lx, dx, _ = ns3["exact3"](arr)
ap, bp = a + 1, b - 1
assert bp % 3 == 0, "the number of left-typed tokens after retyping must be divisible by 3"
p = int(sys.argv[3]) if len(sys.argv) > 3 else bp // 3 - 1
target = ap * bp // 3
print("%s a=%d b=%d exact d=%d; typing (%d, %d), %d laps cost %d, remainder may cost %d, total %d" % (spec, a, b, dx, ap, bp, p, p * ap, target - p * ap, target), flush=True)
Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]


def cyc(x, y):
    d = (x - y) % n
    return min(d, n - d)


best = None; rows = 0; hist = {}
for pr in Rpos:
    near = [q for q in Lpos if cyc(q, pr) <= maxdist]
    for l1, l2 in itertools.combinations(near, 2):
        typ = list(seq); typ[pr] = "L"; typ[l1] = "R"; typ[l2] = "R"
        if not any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n)):
            continue
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = g["remainder"](n, arr, lefts, p)
        if y is None:
            continue
        Ly, dy, _ = ns3["exact3"](y)
        tot = p * ap + dy; rows += 1
        hist[tot - target] = hist.get(tot - target, 0) + 1
        if best is None or tot < best[0]:
            best = (tot, pr, l1, l2, dy, "".join(typ))
print("   typings tried %d; total minus target: %s" % (rows, " ".join("%+d:%d" % (k, hist[k]) for k in sorted(hist))))
if best:
    print("   best total %d (remainder %d) with rho at %d, lambdas at %d and %d, typing %s" % (best[0], best[4], best[1], best[2], best[3], best[5]))
