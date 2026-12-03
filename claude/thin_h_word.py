"""Optimal word of the thin remainder z_t (laps of right jumps) of a ring, shown move by move with token names.
usage: thin_h_word.py t ringspec"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_h.py", encoding="utf-8").read()
ns2 = {"__name__": "thin_h"}; exec(compile(src, "thin_h", "exec"), ns2)
ns = ns2["ns"]
src3 = open(W + "lift_stats.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns3 = {}; exec(compile(src3, "lift_stats", "exec"), ns3)
t = int(sys.argv[1]); spec = sys.argv[2]
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(x[0]), int(x[1])) for x in body.split(",")] * int(rep)
a = len(w); b = sum(g for h, g in w); n = a + b
arr, L = ns2["remainder_h"](w, t)
typ = []; hs = []
for k in range(a - 1, -1, -1):
    typ.append("R"); hs.append(w[k][0]); typ.extend(["L"] * w[k][1])
v = ns3["word_of"](arr)
name = []; ri = 0; li = 0
for p in range(n):
    if typ[p] == "R":
        name.append("R%d" % ri); ri += 1
    else:
        name.append("l%d" % li); li += 1
print("ring %s  a=%d b=%d  thin remainder t=%d: L=%d d=%d (a+3=%d)" % (spec, a, b, t, L, len(v), a + 3))
print("codes of the right-movers in position order:", [t - h for h in hs])
tok = list(range(n))
print("        " + " ".join(name[x] for x in tok))
for mv in v:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        j = tok[ps[0]]; oth = [tok[ps[i]] for i in (1, 2, 3)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = oth[0], oth[1], oth[2], j
    else:
        j = tok[ps[3]]; oth = [tok[ps[i]] for i in (0, 1, 2)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = j, oth[0], oth[1], oth[2]
    print("%-7s %s    %s %s over %s" % (mv, " ".join(name[x] for x in tok), name[j], "right" if right else "left", " ".join(name[x] for x in oth)))
