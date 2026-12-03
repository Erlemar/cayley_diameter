import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
spec, pr, pl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(x[1] for x in w); n = a + b; p = (b - 4) // 3
seq, disp = g["nsd"]["ring_disp"](w)
arr = [(q + disp[q]) % n for q in range(n)]
typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
lefts = [q for q in range(n) if typ[q] == "L"]
y = g["remainder"](n, arr, lefts, p)
# minimal lift of y: displacements
e = [(y[q] - q) % n for q in range(n)]; K = sum(e) // n
order = sorted(range(n), key=lambda q: -e[q]); d = list(e)
for q in order[:K]:
    d[q] -= n
name = []; ri = 0; li = 0
for q in range(n):
    if seq[q] == "R":
        name.append("R%d" % ri + ("*" if q == pr else "")); ri += 1
    else:
        name.append("l%d" % li + ("*" if q == pl else "")); li += 1
print("ring", spec, "rho at", pr, "lambda at", pl, " p =", p)
print("new typing:", "".join(typ))
print("token:       " + " ".join("%4s" % x for x in name))
print("displacement:" + " ".join("%4d" % x for x in d))
L, dy, word = g["ns3"]["exact3"](y)
print("L(y) =", L, " d(y) =", dy, " word:", " ".join(word))
tok = list(range(n))
for mv in word:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        j = tok[ps[0]]; oth = [tok[ps[i]] for i in (1, 2, 3)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = oth[0], oth[1], oth[2], j
    else:
        j = tok[ps[3]]; oth = [tok[ps[i]] for i in (0, 1, 2)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = j, oth[0], oth[1], oth[2]
    print("  %-5s %-4s %s over %-14s   %s" % (mv, name[j], "right" if right else "left ", " ".join(name[t] for t in oth), " ".join(name[t] for t in tok)))
