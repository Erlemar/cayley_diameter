"""Tight rings in any residue class of b on the exact-code lap (lapc.py), minimal lift, with and without left
jumps.  Budget: waste <= e + delta.   usage: test_c.py a b count seed [KMOV] [LMAX]"""
import random
import sys
import time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc, lapx3
import lapreal as lr
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4])
if len(sys.argv) > 5: lapc.KMOV = int(sys.argv[5])
if len(sys.argv) > 6: lapc.LMAX = int(sys.argv[6])
if len(sys.argv) > 7: lapc.RESTR = sys.argv[7] == "1"
if len(sys.argv) > 8: lapc.SMAXR = int(sys.argv[8])
if len(sys.argv) > 9: lapc.NO_RA = sys.argv[9] == "1"
if len(sys.argv) > 10: lapc.PAT = sys.argv[10] == "1"
delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
for left in (False, True):
    lapc.ALLOW_LEFT = left
    rng = random.Random(seed)
    ok = 0; worst = -99; t0 = time.time(); bad = []
    for _ in range(count):
        hs, gz = lapx3.random_ring(a, rng, b) if b % 3 else lapx3.random_ring(a, rng, b)
        hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
        R = lr.Real(hh, gg)
        e = sum(hh)
        L = a * b - e
        # waste must have the parity that makes 3 | L + W and W even
        found = None
        for wm in range(0, (e + delta) // 2 + 1):
            if (L + 2 * wm) % 3:
                continue
            good = lapc.solve(list(R.t), wm)
            if good:
                found = 2 * good[0][2]
                break
        if found is None:
            bad.append(" ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)))
        else:
            ok += 1; worst = max(worst, found - e)
    print("a=%d b=%d (b mod 3 = %d, delta %d), left jumps %s: rings %d, lap within the budget %d, largest waste minus e: %s  (%.0f s)" % (a, b, b % 3, delta, left, count, ok, worst if ok else "-", time.time() - t0))
    for s in bad[:2]:
        print("   none:", s)
