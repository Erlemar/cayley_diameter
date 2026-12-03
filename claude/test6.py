"""Tight rings with b = 1 or 2 modulo 3 on the lap with upgrades (lapx6.py); every schedule replayed.
usage: test6.py a b count seed"""
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx6
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
res = {}
for upmax in (0, (a + delta) // 3):
    lapx6.UPMAX = upmax
    r2 = random.Random(int(sys.argv[4]))
    ok = 0; worst = -99; bad = []
    for _ in range(count):
        hs, gz = lapx6.random_ring(a, r2, b)
        e = sum(hs)
        good = lapx6.solve_ring(hs, gz, 5, 4)
        if good:
            ok += 1
            worst = max(worst, lapx6.LASTW[0] - e)
        else:
            bad.append(" ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)))
    print("a=%d b=%d (b mod 3 = %d, delta %d), at most %d upgrades: rings %d, verified schedule %d, largest waste minus e: %s" % (a, b, b % 3, delta, upmax, count, ok, worst if ok else "-"))
    for s in bad[:2]:
        print("   none:", s)
