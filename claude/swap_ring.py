"""Commuting adjacent swaps on top of the half rotation, as rings with a chosen lift, on the one-lap model.

x = rho_b * product of (p, p+1), p in C (disjoint pairs), n = 2a, a = b, 3 | b, |C| even.
Lift: in a swapped pair the left token is a left-mover and the right token a right-mover that skips exactly it
(h = 1).  The other tokens are free: any b - q of them are left-movers, the rest right-movers with h = 0.
Typing rule tested here: pair the needy right-movers consecutively (the pairing with fewer free tokens inside
the pairs); free tokens inside a pair are left-movers; the a - q free right-movers are put between different
pairs, as a block at the left end or the right end of such a region, regions filled in order.

For every instance the lift is checked against the permutation, then a lap with a loan is searched from every
origin (lapx4.py, right jumps only, no deferred pairs) and replayed on real tokens.

usage: swap_ring.py a q count seed [side=0] [KG=5] [JMAX=3]     side 0: free right-movers at the right end of a
       region (next to the following pair), 1: at the left end
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx4
import lapreal as lr

a = int(sys.argv[1]); q = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
side = int(sys.argv[5]) if len(sys.argv) > 5 else 0
KG = int(sys.argv[6]) if len(sys.argv) > 6 else 5
JMAX = int(sys.argv[7]) if len(sys.argv) > 7 else 3
LMAXV = int(sys.argv[8]) if len(sys.argv) > 8 else 16
MCAPV = int(sys.argv[9]) if len(sys.argv) > 9 else 2
LJ = len(sys.argv) > 10 and sys.argv[10] == "1"
b = a; n = a + b


def random_swaps():
    # q disjoint adjacent pairs on a ring of n positions
    while True:
        starts = sorted(rng.sample(range(n), q))
        ok = all((starts[(i + 1) % q] - starts[i]) % n >= 2 for i in range(q)) if q > 1 else True
        if ok:
            return starts


def typing(starts):
    """returns typ[p] in 'L', 'R' (needy right-mover), 'F' (free right-mover) or None if the rule does not fit"""
    typ = [None] * n
    for p in starts:
        typ[p] = "L"; typ[(p + 1) % n] = "R"
    # free tokens after pair i (between pair i and pair i+1)
    regs = []
    for i in range(q):
        s = (starts[i] + 2) % n
        e = starts[(i + 1) % q]
        regs.append([(s + k) % n for k in range((e - s) % n)])
    # pairing (0,1),(2,3),.. : regions 0, 2, 4, .. are inside pairs; or shifted by one
    for shift in (0, 1):
        inside = [regs[i] for i in range(q) if i % 2 == shift]
        between = [regs[i] for i in range(q) if i % 2 != shift]
        if sum(len(r) for r in inside) <= b - q:
            t = list(typ)
            for r in inside:
                for p in r:
                    t[p] = "L"
            need = a - q
            for r in between:
                k = min(need, len(r))
                need -= k
                rr = r if side == 1 else r[::-1]
                for j, p in enumerate(rr):
                    t[p] = "F" if j < k else "L"
            if need == 0:
                return t
    return None


done = 0; okc = 0; nor = 0; skipped = 0; bad = []
while done < count:
    starts = random_swaps()
    t = typing(starts)
    if t is None:
        skipped += 1
        continue
    # ring letters: right-movers in position order, g = left-movers after each
    rpos = [p for p in range(n) if t[p] in "RF"]
    hh = [1 if t[p] == "R" else 0 for p in rpos]
    gg = [((rpos[(i + 1) % len(rpos)] - rpos[i]) % n) - 1 for i in range(len(rpos))]
    # rotate so that position 0 is a right-mover (lapreal.Real starts the word with a right-mover)
    R = lr.Real(hh, gg)
    arr = [R.t[p] % n for p in range(n)]
    # expected permutation, in the same rotation: position rpos[0] is position 0 of the ring
    w = list(range(n))
    for p in starts:
        w[p], w[(p + 1) % n] = (p + 1) % n, p
    exp = [(w[(rpos[0] + i) % n] + b - rpos[0]) % n for i in range(n)]
    if arr != exp:
        raise AssertionError("the lift is not the swap element")
    done += 1
    lapx4.LJ = LJ; lapx4.DEFER = False; lapx4.LMAX = LMAXV; lapx4.MCAP = MCAPV
    # reading order = right-movers from right to left
    hs = hh[::-1]; gz = gg[::-1]
    # solve_ring expects reading-order letters with g = left-movers on the right of the right-mover
    a_ = len(hh)
    hsr = [hh[a_ - 1 - r] for r in range(a_)]; gsr = [gg[a_ - 1 - r] for r in range(a_)]
    good = lapx4.solve_ring(hsr, gsr, KG, JMAX, True)
    nor += len(good)
    if good:
        okc += 1
    else:
        bad.append("".join(t))
print("a=b=%d, %d swaps: instances %d (rule did not fit: %d); verified schedule %d; origins that work %.1f of %d" % (a, q, done, skipped, okc, nor / max(done, 1), a))
for s in bad[:4]:
    print("   none:", s)
