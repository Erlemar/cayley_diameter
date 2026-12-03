"""Smallest sufficient model at ring level; variants given on the command line.
usage: test_c6.py a b count seed cinit      (variants are built in)"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc2, lapx3
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4]); cinit = int(sys.argv[5])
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
base = dict(CMAX=7, PATL=False, SMAX=1, CINIT=cinit, LMAX=10, MCAP=2, KMOV=3, OMAX=11, NOLEFT=False)
for name, kw in (("any three, credit to 7", {}), ("list 8", {"LMAX": 8}), ("list 9", {"LMAX": 9}), ("offsets to 8", {"OMAX": 8}), ("store 1", {"MCAP": 1}),
                 ("list 8, offsets to 8, store 1", {"LMAX": 8, "OMAX": 8, "MCAP": 1}), ("list 9, offsets to 8, store 1", {"LMAX": 9, "OMAX": 8, "MCAP": 1}),
                 ("credit to 5", {"CMAX": 5}), ("pattern, list 8, offsets 8, store 1", {"PATL": True, "LMAX": 8, "OMAX": 8, "MCAP": 1})):
    for k, v in base.items():
        setattr(lapc2, k, v)
    for k, v in kw.items():
        setattr(lapc2, k, v)
    t0 = time.time(); ok = 0; nor = 0
    for hs, gz in rings:
        good = lapc2.origins(hs, gz)
        ok += 1 if good else 0; nor += len(good)
    print("a=%d b=%d start credit %d, %-36s: rings %d, with a lap %d, origins %.1f of %d  (%.0f s)" % (a, b, cinit, name, count, ok, nor / count, a, time.time() - t0))
