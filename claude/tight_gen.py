"""Generate all tight dense rings up to rotation: a particles, sum of gaps = a, h_i in {1,2},
g_i <= h_(i+1) <= g_i + h_i, sum h even.  Output lines "h0 g0 h1 g1 ...".   usage: tight_gen.py a [maxh=2]"""
import itertools, sys
a = int(sys.argv[1]); maxh = int(sys.argv[2]) if len(sys.argv) > 2 else 2
seen = set()
for h in itertools.product(range(1, maxh + 1), repeat=a):
    if sum(h) % 2:
        continue
    rng = [range(0, min(h[(i + 1) % a], 3) + 1) for i in range(a)]
    for g in itertools.product(*rng):
        if sum(g) != a:
            continue
        if any(h[(i + 1) % a] > g[i] + h[i] for i in range(a)):
            continue
        key = min(tuple((h[(i + r) % a], g[(i + r) % a]) for i in range(a)) for r in range(a))
        if key in seen:
            continue
        seen.add(key)
        print(" ".join("%d %d" % (h[i], g[i]) for i in range(a)))
