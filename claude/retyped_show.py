"""Show the remainder of the retyped lap route as a line: tokens from the left wall to the block, with the number
of left-typed tokens every right-typed token has to pass, and the same-type pairs that have to change order.
usage: retyped_show.py ringspec rho_index offset [width]     (rho_index = index of the right-mover in position order,
offset k: lambda* = the (k+1)-th left-mover on the right of rho*)"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
spec, qi, off = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(x[1] for x in w); n = a + b
width = int(sys.argv[4]) if len(sys.argv) > 4 else (4 if b % 3 == 1 else (5 if b % 3 == 2 else 3))
p = (b - width) // 3
seq, disp = nsd["ring_disp"](w)
arr = [(q + disp[q]) % n for q in range(n)]
Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
hs = [w[a - 1 - i][0] for i in range(a)]; gs = [w[a - 1 - i][1] for i in range(a)]
pr = Rpos[qi]; first = min(range(b), key=lambda m: (Lpos[m] - pr) % n); pl = Lpos[(first + off) % b]
typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
lefts = [q for q in range(n) if typ[q] == "L"]
y = g["remainder"](n, arr, lefts, p)
name = [None] * n; ri = 0; li = 0
for q in range(n):
    if seq[q] == "R":
        name[q] = "R%d(%d%d)" % (ri, hs[ri], gs[ri]) + ("*" if q == pr else ""); ri += 1
    else:
        name[q] = "l%d" % li + ("*" if q == pl else ""); li += 1
s = next(s for s in range(n) if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" and pr in ((s + 1) % n, (s + 2) % n, (s + 3) % n))
base = (s + 4) % n
order = [(base + i) % n for i in range(n)]                      # positions from the left wall to the block
rk = {P: (y[P] - base) % n for P in order}
print("ring %s  rho* = %s  lambda* = %s  width %d  p = %d" % (spec, name[pr], name[pl], width, p))
out = []
for i, P in enumerate(order):
    if typ[P] == "R":
        passed = sum(1 for j in range(i + 1, n) if typ[order[j]] == "L" and rk[order[j]] < rk[P])
        over = [name[order[j]] for j in range(i + 1, n) if typ[order[j]] == "R" and rk[order[j]] < rk[P]]
        out.append("%s:%d%s" % (name[P], passed, ("+over " + ",".join(over)) if over else ""))
    else:
        over = [name[order[j]] for j in range(i) if typ[order[j]] == "L" and rk[order[j]] > rk[P]]
        out.append("%s%s" % (name[P], ("<" + ",".join(over)) if over else ""))
print("line (left wall first; right-typed token:number of left-typed tokens to pass; l<x means it ends on the left of x):")
print("  " + " ".join(out))
print("  far from place:", max(abs(rk[P] - i) for i, P in enumerate(order)))
