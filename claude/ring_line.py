"""General model of the line of the retyped lap route (width 4, b = 1 mod 3), checked against the remainder y.

Ring with right-movers R_i (letter (h_i; g_i)) and a retyped pair: rho* (a right-mover, now left-typed) and lambda*
(a left-mover, now right-typed).  Cut the ring after the first three left-typed tokens that follow some right-typed
token (the block).  MODEL of the line, by positions:
  * every right-mover moves 4 - h_i places to the right; lambda* moves 4 + h' places, h' = number of right-movers
    that skip lambda* in the ring;
  * the left-typed tokens keep their order, except the one in the 4th left-typed place after rho*: it ends before
    the h_rho left-typed tokens in front of it.
usage: ring_line.py a b count seed [maxoff=4]

For b = 2 mod 3 the same with width 5: (b - 5)/3 laps, right-movers move 5 - h_i, lambda* moves 5 + h', and the
exception is the 5th left-typed place after rho*."""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns = g["ns"]


def true_lines(n, y, typ):
    """all cuts: (base, rk) with rk[i] = target index of the token at line index i"""
    out = []
    for s in range(n):
        if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L":
            base = (s + 4) % n; rk = [None] * n; mx = 0
            for P in range(n):
                i = (P - base) % n; t = (y[P] - base) % n; rk[i] = t; mx = max(mx, abs(t - i))
            if mx < n // 2:
                out.append((base, rk))
    return out


def model_line(n, seq, hs_at, typ, pr, pl, base, WD=4):
    """rk of the model for the cut at base; None if the model does not give a line"""
    # h' of lambda*: right-movers of the ring that skip the left-mover at pl
    hl = 0
    for q in range(n):
        if seq[q] == "R":
            cnt = 0; x = q
            while cnt < hs_at[q]:
                x = (x - 1) % n
                if seq[x] == "L":
                    cnt += 1
                    if x == pl:
                        hl += 1
    order = [(base + i) % n for i in range(n)]      # positions in line order
    final = [None] * n; used = [False] * n
    for i, P in enumerate(order):
        if typ[P] == "R":
            d = (WD + hl) if P == pl else (WD - hs_at[P])
            t = i + d
            if t >= n or used[t]:
                return None
            final[i] = t; used[t] = True
    # the left-typed tokens in line order, with the exception
    lefts = [i for i, P in enumerate(order) if typ[P] == "L"]
    # the 4th left-typed place after rho* (cyclically, in the ring)
    x = pr; cnt = 0
    while cnt < WD:
        x = (x + 1) % n
        if typ[x] == "L":
            cnt += 1
    i4 = order.index(x); k4 = lefts.index(i4); hr = hs_at[pr]
    if k4 - hr < 0:
        return None
    lf = lefts[:k4 - hr] + [i4] + lefts[k4 - hr:k4] + lefts[k4 + 1:]
    free = [t for t in range(n) if not used[t]]
    for t, i in zip(free, lf):
        final[i] = t
    return final


def main():
    a, b, count, seed = map(int, sys.argv[1:5]); maxoff = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    assert b % 3 in (1, 2); WD = 4 if b % 3 == 1 else 5
    rng = random.Random(seed); cuts = 0; same = 0; nomodel = 0; shown = 0
    for it in range(count):
        w = ns["random_ring"](a, b, rng); n = a + b; p = (b - WD) // 3
        seq, disp = nsd["ring_disp"](w)
        arr = [(q + disp[q]) % n for q in range(n)]
        Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
        hs_at = {}
        for idx, q in enumerate(Rpos):
            hs_at[q] = w[a - 1 - idx][0]
        for pr in Rpos:
            first = min(range(b), key=lambda m: (Lpos[m] - pr) % n)
            for off in range(0, maxoff + 1):
                pl = Lpos[(first + off) % b]
                typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
                lefts = [q for q in range(n) if typ[q] == "L"]
                y = g["remainder"](n, arr, lefts, p)
                if y is None:
                    continue
                for base, rk in true_lines(n, y, typ):
                    cuts += 1
                    m = model_line(n, seq, hs_at, typ, pr, pl, base, WD)
                    if m is None:
                        nomodel += 1
                    elif m == rk:
                        same += 1
                    elif shown < 4:
                        shown += 1
                        print("DIFFERENT: ring %s rho at %d lambda at %d (offset %d) cut %d" % (",".join("%d%d" % t for t in w), pr, pl, off, base))
                        print("   true ", rk); print("   model", m)
    print("type (%d,%d): rings %d, lines (cuts) %d, model equal to the remainder %d, model not defined %d" % (a, b, count, cuts, same, nomodel))


main()
