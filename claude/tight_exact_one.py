"""Exact distance of given tight rings.  usage: tight_exact_one.py maxnodes ring [ring...]; ring = h1g1,h2g2,...xREP e.g. 11x8"""
import sys, importlib.util, time
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
maxnodes = int(sys.argv[1])
for spec in sys.argv[2:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(g for h, g in w); e = sum(h for h, g in w); n = a + b
    ok = all(ns["tight"](w[i - 1], w[i]) for i in range(a))
    arr = ns["build"](w); t0 = time.time()
    L, d = ns["exact"](arr, maxnodes)
    X = n * n // 4; D = (X + 4) // 3
    print("%-22s a=%d b=%d n=%d tight=%s e=%d L=%d d=%s W=%s  (D=%d, bound floor((ab+4)/3)=%d)  %.1fs" % (spec, a, b, n, ok, e, L, d, None if d is None else 3 * d - L, D, (a * b + 4) // 3, time.time() - t0), flush=True)
