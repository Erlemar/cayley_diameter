"""Random tight rings: a right-movers, a left-movers, h_i in {1,2}, max(0, h_(i+1) - h_i) <= g_i <= h_(i+1),
sum g = a, sum h even.  Output lines "h0 g0 h1 g1 ...".    usage: tight_sample.py a count seed [alt]
With the 4th argument "alt" the alternating ring (all h = 1, all g = 1) is put first."""
import random, sys
a = int(sys.argv[1]); count = int(sys.argv[2]); rng = random.Random(int(sys.argv[3]))
out = set()
if len(sys.argv) > 4 and sys.argv[4] == "alt":
    print(" ".join("1 1" for _ in range(a)))
while len(out) < count:
    h = [rng.choice((1, 2)) for _ in range(a)]
    if sum(h) % 2:
        continue
    g = [rng.randint(max(0, h[(i + 1) % a] - h[i]), h[(i + 1) % a]) for i in range(a)]
    if sum(g) != a:
        continue
    key = min(tuple((h[(i + r) % a], g[(i + r) % a]) for i in range(a)) for r in range(a))
    if key in out:
        continue
    out.add(key)
    print(" ".join("%d %d" % (h[i], g[i]) for i in range(a)))
