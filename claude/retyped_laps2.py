"""As retyped_laps.py, for every residue of b and every number p of laps: best total p a + d(y) over the retyped
typings with a block, compared with the budget floor((ab+4)/3) and the exact distance.
usage: retyped_laps2.py ringspec...      or      retyped_laps2.py random a b count seed"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
ns3 = g["ns3"]; nsd = g["nsd"]; ns = g["ns"]


def study2(w):
    a = len(w); b = sum(x[1] for x in w); n = a + b
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    budget = (a * b + 4) // 3
    Lx, dx, _ = ns3["exact3"](arr)
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    out = []
    for p in range(1, (b - 2) // 3 + 1):
        best = None; cnt = 0; within = 0
        for pr in Rpos:
            for pl in Lpos:
                typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
                if not any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n)):
                    continue
                lefts = [q for q in range(n) if typ[q] == "L"]
                y = g["remainder"](n, arr, lefts, p)
                if y is None:
                    continue
                Ly, dy, _ = ns3["exact3"](y); cnt += 1
                tot = dy + p * a
                if tot <= budget:
                    within += 1
                if best is None or tot < best:
                    best = tot
        out.append((p, best, cnt, within))
    print("%-30s a=%d b=%d e=%d exact d=%d budget %d:" % (",".join("%d%d" % t for t in w), a, b, sum(x[0] for x in w), dx, budget) +
          "".join("   p=%d: best %s, within budget %d of %d" % t for t in out), flush=True)
    return dx, budget, out


if __name__ == "__main__":
    if sys.argv[1] == "random":
        a, b, count, seed = map(int, sys.argv[2:6]); rng = random.Random(seed); bad = 0
        for it in range(count):
            w = ns["random_ring"](a, b, rng)
            dx, budget, out = study2(w)
            if not any(t[1] is not None and t[1] <= budget for t in out):
                bad += 1
        print("rings %d, rings where no retyped lap route is within the budget: %d" % (count, bad))
    else:
        for spec in sys.argv[1:]:
            body, rep = (spec.split("x") + ["1"])[:2]
            study2([(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep))
