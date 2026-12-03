"""Margin of the retyped lap route by number of laps, with the exact ring solver (tight3.exe).  For a tight ring,
every right-mover rho* and lambda* = the second left-mover on its right, p laps: margin = budget - p a - d(y).
usage: retyped_margin2.py ringspec p1 [p2 ...]"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns3 = g["ns3"]
spec = sys.argv[1]
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(x[1] for x in w); n = a + b
seq, disp = nsd["ring_disp"](w)
arr = [(q + disp[q]) % n for q in range(n)]
budget = (a * b + 4) // 3
Lx, dx, _ = ns3["exact3"](arr)
Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
print("%s a=%d b=%d exact d=%d budget %d" % (spec, a, b, dx, budget), flush=True)
for p in map(int, sys.argv[2:]):
    res = []
    for qi, pr in enumerate(Rpos):
        first = min(range(b), key=lambda m: (Lpos[m] - pr) % n); pl = Lpos[(first + 1) % b]
        typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
        if not any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n)):
            res.append("."); continue
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = g["remainder"](n, arr, lefts, p)
        Ly, dy, _ = ns3["exact3"](y)
        res.append(str(budget - p * a - dy))
    print("   p=%d (width %d): margin for each right-mover: %s" % (p, b - 3 * p, " ".join(res)), flush=True)
