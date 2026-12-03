"""Balanced tight rings that contain a cramped stretch: the pattern C L B A (h = 1, 2, 2 going right, one
left-mover per three right-movers) repeated m times, completed at random.  Output lines "h0 g0 h1 g1 ..." with
g_i = number of left-movers after right-mover i (rightward indexing), as in tight_gen.py.
usage: cramped_rings.py a m count seed"""
import random, sys
a = int(sys.argv[1]); m = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
pre_h = [1, 2, 2] * m
pre_g = [1, 0, 0] * m
out = set(); tries = 0
while len(out) < count and tries < 3000000:
    tries += 1
    k = a - 3 * m
    h = pre_h + [rng.choice((1, 2)) for _ in range(k)]
    if sum(h) % 2:
        continue
    g = pre_g[:3 * m - 1] + [0] * (k + 1)
    for i in range(3 * m - 1, a):
        lo = max(0, h[(i + 1) % a] - h[i]); hi = h[(i + 1) % a]
        g[i] = rng.randint(lo, hi)
    if any(not (max(0, h[(i + 1) % a] - h[i]) <= g[i] <= h[(i + 1) % a]) for i in range(a)):
        continue
    if sum(g) != a:
        continue
    key = (tuple(h), tuple(g))
    if key in out:
        continue
    out.add(key)
    print(" ".join("%d %d" % (h[i], g[i]) for i in range(a)))
