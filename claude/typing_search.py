"""Lemma 23 with other typings.  For a tight ring: typing = ring typing with a chosen SET of right-movers made
left-typed (and optionally left-movers made right-typed); p laps of right jumps (cost p * number of right-typed);
exact distance of the remainder.  Tries: (A) all right-movers with h = 2 made left-typed; (B) every single
right-mover made left-typed (no partner).  Prints totals against the budget and the exact distance.
usage: typing_search.py ringspec..."""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
ns3 = g["ns3"]; nsd = g["nsd"]


def has_block(typ, n):
    return any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n))


for spec in sys.argv[1:]:
    body, rep = (spec.split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(x[1] for x in w); n = a + b
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    budget = (a * b + 4) // 3
    Lx, dx, _ = ns3["exact3"](arr)
    Rpos = [q for q in range(n) if seq[q] == "R"]
    hs = [w[a - 1 - i][0] for i in range(a)]
    print("%s a=%d b=%d exact d=%d budget %d" % (spec, a, b, dx, budget))
    # (A) all h = 2 right-movers left-typed
    typ = list(seq); k = 0
    for i, pr in enumerate(Rpos):
        if hs[i] == 2:
            typ[pr] = "L"; k += 1
    if has_block(typ, n) and k > 0:
        lefts = [q for q in range(n) if typ[q] == "L"]; aT = n - len(lefts); bT = len(lefts)
        res = []
        for p in range(1, bT // 3 + 2):
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            Ly, dy, _ = ns3["exact3"](y)
            res.append("p=%d: %d+%d=%d" % (p, p * aT, dy, p * aT + dy))
        print("   (A) the %d right-movers with h = 2 left-typed (right-typed %d, left-typed %d): %s" % (k, aT, bT, "  ".join(res)))
    else:
        print("   (A) no block or no h = 2")
    # (B) one right-mover left-typed
    best = None
    for i, pr in enumerate(Rpos):
        typ = list(seq); typ[pr] = "L"
        if not has_block(typ, n):
            continue
        lefts = [q for q in range(n) if typ[q] == "L"]; aT = n - len(lefts); bT = len(lefts)
        for p in range(1, bT // 3 + 2):
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            Ly, dy, _ = ns3["exact3"](y)
            tot = p * aT + dy
            if best is None or tot < best[0]:
                best = (tot, i, hs[i], p, dy)
    print("   (B) one right-mover left-typed: best total %s" % (str(best),))
