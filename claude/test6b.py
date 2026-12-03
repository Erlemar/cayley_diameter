"""Tight rings with b = 1 modulo 3: the lap with extra pairings under restrictions an automaton can enforce.
usage: test6b.py a b count seed"""
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx6
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4])
for name, upmod, jmax, kg in (("any position, 4 jumps", 0, 4, 5), ("every third position, 4 jumps", 3, 4, 5), ("every third position, 3 jumps", 3, 3, 5), ("any position, 3 jumps", 0, 3, 5), ("any position, 5 jumps", 0, 5, 5)):
    lapx6.UPMAX = (a + 2) // 3; lapx6.UPMOD = upmod
    r2 = random.Random(seed)
    ok = 0; worst = -99; bad = []
    for _ in range(count):
        hs, gz = lapx6.random_ring(a, r2, b)
        e = sum(hs)
        if lapx6.solve_ring(hs, gz, kg, jmax):
            ok += 1; worst = max(worst, lapx6.LASTW[0] - e)
        else:
            bad.append(" ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)))
    print("a=%d b=%d, upgrades at %s: rings %d, verified schedule %d, largest waste minus e: %s" % (a, b, name, count, ok, worst if ok else "-"))
    for s in bad[:2]:
        print("   none:", s)
