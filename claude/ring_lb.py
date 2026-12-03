"""Lower bounds printed by tight2.exe for given rings (no search).  usage: ring_lb.py ring [ring...]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
for spec in sys.argv[1:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(g for h, g in w); e = sum(h for h, g in w); n = a + b
    arr = ns["build"](w)
    out = subprocess.run([W + "tight2.exe", "one", str(n), "1", ",".join(map(str, arr)), "10"], capture_output=True, text=True).stdout
    head = out.splitlines()[0]
    vals = dict(x.split("=") for x in head.split() if "=" in x)
    L = int(vals["L"]); lb = int(vals["LB'"]); ps = int(vals["PhiStar"])
    print("%-26s a=%d b=%d n=%d e=%d L=%d  PhiStar=%d  LB=%d  so W >= %d   (budget e+delta: W <= %d)" % (spec, a, b, n, e, L, ps, lb, 3 * lb - L, 3 * ((a * b + 4) // 3) - L))
