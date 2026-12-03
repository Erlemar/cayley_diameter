"""Margin of the retyped lap route by width.  For a tight ring, every right-mover rho* and lambda* = the second
left-mover on its right: least number of monotone moves of the line of width t (p = (b - t)/3 laps first), and the
margin  floor((ab+4)/3) - p a - cost.  usage: retyped_margin.py width ringspec..."""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
width = int(sys.argv[1])
for spec in sys.argv[2:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(x[1] for x in w); n = a + b
    p = (b - width) // 3
    if b - 3 * p != width or p < 0:
        print(spec, "width does not fit"); continue
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    rem_budget = (a * b + 4) // 3 - p * a
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    res = []
    for qi, pr in enumerate(Rpos):
        first = min(range(b), key=lambda m: (Lpos[m] - pr) % n); pl = Lpos[(first + 1) % b]
        typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = g["remainder"](n, arr, lefts, p) if p > 0 else list(arr)
        best = None
        for s in range(n):
            if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L":
                base = (s + 4) % n; rk = [None] * n; mx = 0
                for P in range(n):
                    i = (P - base) % n; t = (y[P] - base) % n; rk[i] = t; mx = max(mx, abs(t - i))
                if mx >= n // 2:
                    continue
                out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(rem_budget + 2)], capture_output=True, text=True).stdout
                M = int(out.split()[0].split("=")[1])
                if M >= 0 and (best is None or M < best):
                    best = M
        res.append("." if best is None else str(rem_budget - best))
    print("%-36s a=%d b=%d width %d p=%d budget of the line %d; margin for each right-mover: %s" % (spec, a, b, width, p, rem_budget, " ".join(res)), flush=True)
