"""Exact waste of the thin remainders y_s of given rings.  usage: thin_one.py smax ring [ring...]   ring = letters x repetitions"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_remainder.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns2 = {}; exec(compile(src, "thin_remainder", "exec"), ns2)
ns = ns2["ns"]
smax = int(sys.argv[1])
for spec in sys.argv[2:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(g for h, g in w); e = sum(h for h, g in w); delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
    out = []
    for s in range(1, min(smax, a - 1) + 1):
        if (a - s) % 3:
            continue
        r = ns2["remainder"](w, s)
        if r is None:
            out.append("s%d:-" % s); continue
        L2, d2 = ns["exact"](r[0], 400000000)
        out.append("s%d: L=%d d=%s W=%s" % (s, L2, d2, None if d2 is None else 3 * d2 - L2))
    print("%-20s a=%d b=%d e=%d budget %d | %s" % (spec, a, b, e, e + delta, " | ".join(out)), flush=True)
