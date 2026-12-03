"""Eager rules in the automaton model at ring level.  usage: test_c7.py a b count seed cinit rstr cmax"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc2, lapx3
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4]); cinit = int(sys.argv[5]); patl = sys.argv[6] == "2"; cmax = int(sys.argv[7])
H = lapx3.H; G = lapx3.G
def ring(rng):
    while True:
        w = [rng.randrange(6)]
        while len(w) < a:
            c = rng.randrange(6)
            if G[c] <= H[w[-1]] <= G[c] + H[c]:
                w.append(c)
        if G[w[0]] <= H[w[-1]] <= G[w[0]] + H[w[0]] and sum(G[c] for c in w) == b:
            return [H[c] for c in w], [G[c] for c in w]
rng = random.Random(seed)
rings = [ring(rng) for _ in range(count)]
base = dict(CMAX=cmax, PATL=patl, SMAX=1, CINIT=cinit, LMAX=8, MCAP=1, KMOV=3, OMAX=8, NOLEFT=False, EAGER_DROP=False, EAGER_STORE=False)
for name, kw in (("no eager rule", {}), ("eager drop", {"EAGER_DROP": True}), ("eager store", {"EAGER_STORE": True}), ("eager drop and store", {"EAGER_DROP": True, "EAGER_STORE": True})):
    for k, v in base.items():
        setattr(lapc2, k, v)
    for k, v in kw.items():
        setattr(lapc2, k, v)
    t0 = time.time(); ok = 0; nor = 0
    for hs, gz in rings:
        good = lapc2.origins(hs, gz)
        ok += 1 if good else 0; nor += len(good)
    print("a=%d b=%d, %-22s: rings %d, with a lap %d, origins %.1f of %d  (%.0f s)" % (a, b, name, count, ok, nor / count, a, time.time() - t0))
