"""Statistics for the retyped lap route on lines: which local contexts of the retyped right-mover always work?
For random tight rings of type (a, b): every right-mover rho* (position index i), lambda* = the k-th left-mover on its
right (k = 2..maxoff+1, i.e. offsets 1..maxoff past the first one), line cost of the remainder against the budget.
The context is the list of letters (h g) of the right-movers i-1, i, i+1, i+2 in position order.
Appends lines "context offset result" to an output file.
usage: retyped_stats.py a b count seed outfile [maxoff=3]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_line2.py", encoding="utf-8").read()
g2 = {"__name__": "retyped_line2"}; exec(compile(src, "retyped_line2", "exec"), g2)
g = g2["g"]; nsd = g2["nsd"]; ns = g2["ns"]
a, b, count, seed, outfile = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
maxoff = int(sys.argv[6]) if len(sys.argv) > 6 else 3
rng = random.Random(seed)
width = b % 3 + 3 if b % 3 != 0 else 3
if width == 3 + 0:
    width = 3
p = (b - width) // 3
with open(outfile, "a", encoding="utf-8") as fo:
    for it in range(count):
        w = ns["random_ring"](a, b, rng); n = a + b
        seq, disp = nsd["ring_disp"](w)
        arr = [(q + disp[q]) % n for q in range(n)]
        rem_budget = (a * b + 4) // 3 - p * a
        Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
        letters = [w[a - 1 - i] for i in range(a)]          # position order
        for i, pr in enumerate(Rpos):
            first = min(range(b), key=lambda m: (Lpos[m] - pr) % n)
            ctx = " ".join("%d%d" % letters[(i + d) % a] for d in (-2, -1, 0, 1, 2, 3))
            for off in range(1, maxoff + 1):
                pl = Lpos[(first + off) % b]
                typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
                lefts = [q for q in range(n) if typ[q] == "L"]
                y = g["remainder"](n, arr, lefts, p)
                if y is None:
                    continue
                M = g2["line_cost"](n, y, typ, rem_budget + 2)
                res = "noblock" if M is None else ("ok" if M <= rem_budget else "over%d" % (M - rem_budget))
                fo.write("%s | %d | %s | %s\n" % (ctx, off, res, ",".join("%d%d" % t for t in w))); fo.flush()
print("done")
