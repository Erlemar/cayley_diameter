"""Laps in a retyped lift.  For a tight ring x with b = 1 mod 3 (or any b with t = b - 3p >= 2): carry one right-mover
rho and one left-mover lambda the other way round.  In the new typing a block of three left-typed tokens with a
right-typed token on their left is a usable moment at time 0, so by the mirror of Lemma 22 (laps of right jumps
first, then any word for the remainder)   d(x) <= p a + d(y),   y(q) = x(q) - 3p for right-typed q,
y(l_m) = x(l_(m+3p)) - 3p for the left-typed positions l_1 < ... < l_b.
The script computes d(y) exactly (tight3.exe) for every choice of (rho, lambda) that gives such a block.
usage: retyped_laps.py ringspec [p]      or      retyped_laps.py random a b count seed"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src3 = open(W + "exact3.py", encoding="utf-8").read()
ns3 = {"__name__": "exact3"}; exec(compile(src3, "exact3", "exec"), ns3)
srcd = open(W + "deletion_test.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
nsd = {}; exec(compile(srcd, "deletion_test", "exec"), nsd)
ns = ns3["ns"]


def remainder(n, arr, lefts, p):
    """y for p laps of right jumps in the typing whose left-typed positions are lefts (sorted)"""
    b = len(lefts); y = [None] * n; ls = set(lefts)
    for q in range(n):
        if q not in ls:
            y[q] = (arr[q] - 3 * p) % n
    for m in range(b):
        y[lefts[m]] = (arr[lefts[(m + 3 * p) % b]] - 3 * p) % n
    return y if sorted(y) == list(range(n)) else None


def study(w, p=None, verbose=True, cache=None):
    a = len(w); b = sum(g for h, g in w); n = a + b
    if p is None:
        p = (b - 4) // 3
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    budget = (a * b + 4) // 3
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    # the plain ring remainder, for comparison
    y0 = remainder(n, arr, Lpos, p)
    L0, d0, _ = ns3["exact3"](y0)
    best = None; rows = []
    for pr in Rpos:
        for pl in Lpos:
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            block = any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n))
            if not block:
                continue
            lefts = [q for q in range(n) if typ[q] == "L"]
            y = remainder(n, arr, lefts, p)
            if y is None:
                continue
            Ly, dy, _ = ns3["exact3"](y)
            rows.append((dy, pr, pl, Ly))
            if best is None or dy < best[0]:
                best = (dy, pr, pl, Ly)
    if verbose:
        print("%-36s a=%d b=%d p=%d budget %d: plain remainder d=%d (needs a usable moment); retyped with a block: %d choices, d(y) from %d to %d, best total %d (rho at %d, lambda at %d, L(y)=%d); choices within the budget: %d" % (
            ",".join("%d%d" % t for t in w), a, b, p, budget, d0, len(rows), min(r[0] for r in rows) if rows else -1, max(r[0] for r in rows) if rows else -1,
            (best[0] + p * a) if best else -1, best[1] if best else -1, best[2] if best else -1, best[3] if best else -1, sum(1 for r in rows if r[0] + p * a <= budget)), flush=True)
    return budget, d0, rows


if __name__ == "__main__":
    if sys.argv[1] == "random":
        a, b, count, seed = map(int, sys.argv[2:6]); rng = random.Random(seed); bad = 0
        for it in range(count):
            w = ns["random_ring"](a, b, rng)
            budget, d0, rows = study(w)
            p = (b - 4) // 3
            if not rows or min(r[0] for r in rows) + p * a > budget:
                bad += 1
        print("rings %d, rings where no retyped choice is within the budget: %d" % (count, bad))
    else:
        body, rep = (sys.argv[1].split("x") + ["1"])[:2]
        w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
        study(w, int(sys.argv[2]) if len(sys.argv) > 2 else None)
