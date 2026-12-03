import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
for spec in sys.argv[1:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(x[1] for x in w); n = a + b; p = (b - 4) // 3
    budget, d0, rows = g["study"](w, verbose=False)
    seq, disp = g["nsd"]["ring_disp"](w)
    print(spec, "pattern", "".join(seq), "budget for the remainder", budget - p * a, "plain", d0)
    tab = {}
    for dy, pr, pl, Ly in rows:
        tab.setdefault(pr, []).append((pl, dy, Ly))
    for pr in sorted(tab):
        print("  rho at %2d: " % pr + "  ".join("lam %d: d=%d L=%d" % t for t in sorted(tab[pr])))
