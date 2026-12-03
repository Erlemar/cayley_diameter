"""Retyped lap route on a line, without the ring solver.  For a tight ring and every retyping (rho*, lambda*) with a
block: the remainder y of Lemma 23 with p = floor((b - 2)/3) or one less (width t = b - 3p in 2..7), cut on the right
of the block, least number of monotone moves on the line (segcost2.exe line), compared with the budget
floor((ab+4)/3) - p a.  Prints for every right-mover rho* which offsets of lambda* (in left-movers to the right of
rho*) are within the budget.
usage: retyped_line2.py ringspec [width] [maxoff]      or      retyped_line2.py random a b count seed [width] [maxoff]"""
import sys, subprocess, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns = g["ns"]


def line_cost(n, y, typ, tmax):
    best = None
    for s in range(n):
        if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L":
            base = (s + 4) % n; rk = [None] * n; mx = 0
            for P in range(n):
                i = (P - base) % n; t = (y[P] - base) % n; rk[i] = t; mx = max(mx, abs(t - i))
            if mx >= n // 2:
                continue
            out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(tmax)], capture_output=True, text=True).stdout
            M = int(out.split()[0].split("=")[1])
            if M >= 0 and (best is None or M < best):
                best = M
    return best


def study(w, width=None, maxoff=4, verbose=True):
    a = len(w); b = sum(x[1] for x in w); n = a + b
    if width is None:
        width = 4 + (b - 4) % 3 if (b - 4) % 3 != 2 else 3
    p = (b - width) // 3; assert b - 3 * p == width
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    rem_budget = (a * b + 4) // 3 - p * a
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    hs = []; 
    for k in range(a - 1, -1, -1):
        hs.append(w[k][0])
    good_q = 0; lines = []; tried_q = 0
    for qi, pr in enumerate(Rpos):
        # left-movers to the right of rho*, in order
        cand = [Lpos[(next(i for i, x in enumerate(Lpos) if x > pr) if any(x > pr for x in Lpos) else 0) % b]]
        first = Lpos.index(cand[0]); res = []
        for off in range(1, maxoff + 1):
            pl = Lpos[(first + off) % b]
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            lefts = [q for q in range(n) if typ[q] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                res.append("?"); continue
            M = line_cost(n, y, typ, rem_budget + 2)
            res.append("." if M is None else ("ok" if M <= rem_budget else "+%d" % (M - rem_budget)))
        if any(r == "ok" for r in res):
            good_q += 1
        if any(r != "." for r in res):
            tried_q += 1
        lines.append("h=%d:%s" % (hs[qi], "/".join(res)))
    if verbose:
        print("%-40s a=%d b=%d width %d p=%d budget for the remainder %d; right-movers with a working lambda* among the next %d: %d of %d (with a block: %d)" % (
            ",".join("%d%d" % t for t in w), a, b, width, p, rem_budget, maxoff, good_q, a, tried_q), flush=True)
        print("     " + "  ".join(lines), flush=True)
    return good_q, tried_q


if __name__ == "__main__":
    if sys.argv[1] == "random":
        a, b, count, seed = map(int, sys.argv[2:6]); width = int(sys.argv[6]) if len(sys.argv) > 6 else None; maxoff = int(sys.argv[7]) if len(sys.argv) > 7 else 4
        rng = random.Random(seed); none = 0
        for it in range(count):
            w = ns["random_ring"](a, b, rng)
            gq, tq = study(w, width, maxoff)
            none += (gq == 0)
        print("rings %d, rings without any working choice: %d" % (count, none))
    else:
        body, rep = (sys.argv[1].split("x") + ["1"])[:2]
        w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
        study(w, int(sys.argv[2]) if len(sys.argv) > 2 else None, int(sys.argv[3]) if len(sys.argv) > 3 else 4)
