"""Random lifts without same-type crossings that need not be tight (h in {0,1,2}, any gaps), a right-movers and
b left-movers, 3 | b, even sum of h; one lap with a loan, with and without left jumps (lapx4.py), every schedule
replayed on real tokens.   usage: gen_test4.py a b count seed p0 [show]     p0 = probability of h = 0"""
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx4
import lapreal as lr
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4])); p0 = float(sys.argv[5])
show = int(sys.argv[6]) if len(sys.argv) > 6 else 3
def gen():
    while True:
        # gaps: a composition of b into a parts
        cuts = sorted(rng.randrange(b + 1) for _ in range(a - 1))
        g = [y - x for x, y in zip([0] + cuts, cuts + [b])]
        h = [0 if rng.random() < p0 else rng.choice((1, 2)) for _ in range(a)]
        # reading order: h_prev <= g + h
        if any(h[k - 1] > g[k] + h[k] for k in range(a)):
            continue
        if sum(h) % 2 or sum(h) == 0:
            continue
        hh = [h[a - 1 - r] for r in range(a)]; gg = [g[a - 1 - r] for r in range(a)]
        try:
            lr.Real(hh, gg)
        except ValueError:
            continue
        return h, g
res = {True: 0, False: 0}; bad = []
rings = [gen() for _ in range(count)]
lapx4.DEFER = False
for lj in (False, True):
    lapx4.LJ = lj
    for h, g in rings:
        good = lapx4.solve_ring(h, g, 5, 3)
        if good:
            res[lj] += 1
        elif lj:
            bad.append((h, g))
print("a=%d b=%d, P(h=0)=%.2f: rings %d; verified schedule with right jumps only: %d; with left jumps: %d" % (a, b, p0, count, res[False], res[True]))
for h, g in bad[:show]:
    print("   none:", " ".join("%d;%d" % (x, y) for x, y in zip(h, g)))
