"""Is a flat stretch a universal place for the retyped pair?  Random tight rings of type (a0, b0) are extended by a
stretch (1;1)^m (so type (a0 + m, b0 + m)); rho* is the second right-mover of the stretch and lambda* the left-mover
after the third.  Line cost of the remainder against the budget.
usage: retyped_flatctx.py a0 b0 m count seed outfile"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_line2.py", encoding="utf-8").read()
g2 = {"__name__": "retyped_line2"}; exec(compile(src, "retyped_line2", "exec"), g2)
g = g2["g"]; nsd = g2["nsd"]; ns = g2["ns"]
a0, b0, m, count, seed, outfile = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = random.Random(seed); done = 0; ok = 0
with open(outfile, "a", encoding="utf-8") as fo:
    while done < count:
        w0 = ns["random_ring"](a0, b0, rng)
        # insert the stretch at a place where the ring stays tight: (1;1) after h_prev needs 1 <= h_prev <= 2 (always), and the letter after the stretch needs g <= 1 <= g + h
        k = rng.randrange(a0)
        w = w0[:k] + [(1, 1)] * m + w0[k:]
        a = len(w)
        if not all(ns["tight"](w[i - 1], w[i]) for i in range(a)):
            continue
        b = sum(x[1] for x in w); n = a + b
        if b % 3 != 1:
            continue
        p = (b - 4) // 3
        seq, disp = nsd["ring_disp"](w)
        arr = [(q + disp[q]) % n for q in range(n)]
        rem_budget = (a * b + 4) // 3 - p * a
        Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
        # the stretch occupies letters k .. k+m-1 in reading order, i.e. position indices a-1-(k+m-1) .. a-1-k
        lo = a - 1 - (k + m - 1)
        qi = lo + 1; pr = Rpos[qi]
        first = min(range(b), key=lambda mm: (Lpos[mm] - pr) % n); pl = Lpos[(first + 1) % b]
        typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = g["remainder"](n, arr, lefts, p)
        M = g2["line_cost"](n, y, typ, rem_budget + 3)
        res = "noline" if M is None else ("ok" if M <= rem_budget else "over%d" % (M - rem_budget))
        fo.write("%s | %s | budget %d cost %s\n" % (res, ",".join("%d%d" % t for t in w), rem_budget, M)); fo.flush()
        done += 1; ok += (res == "ok")
print("rings %d, within the budget %d" % (done, ok))
