"""Smallest sufficient model for b = 1 modulo 3 at ring level.  usage: test_c5.py a b count seed"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc2, lapx3
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4])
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
base = dict(CMAX=4, PATL=True, SMAX=1, CINIT=0, LMAX=10, MCAP=2, KMOV=3, OMAX=11, NOLEFT=False)
for name, kw in (("base (credit to 4)", {}), ("no left jumps", {"NOLEFT": True}), ("no left jumps, credit to 7", {"NOLEFT": True, "CMAX": 7}), ("offsets to 8", {"OMAX": 8}), ("list 8", {"LMAX": 8}),
                 ("store 1", {"MCAP": 1}), ("list 8, offsets to 8, store 1", {"LMAX": 8, "OMAX": 8, "MCAP": 1}), ("credit to 3", {"CMAX": 3}), ("credit to 2", {"CMAX": 2})):
    for k, v in base.items():
        setattr(lapc2, k, v)
    for k, v in kw.items():
        setattr(lapc2, k, v)
    t0 = time.time(); ok = 0; nor = 0
    for hs, gz in rings:
        good = lapc2.origins(hs, gz)
        ok += 1 if good else 0; nor += len(good)
    print("a=%d b=%d, %-30s: rings %d, with a lap %d, origins %.1f of %d  (%.0f s)" % (a, b, name, count, ok, nor / count, a, time.time() - t0))
