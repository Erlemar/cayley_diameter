"""Variants of the automaton model for b = 2 modulo 3 at ring level.  usage: test_c4.py a b count seed"""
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
for name, kw in (("base (credit to 7)", {}), ("left jumps over any three", {"PATL": False}), ("small codes to 2, any three", {"PATL": False, "SMAX": 2}),
                 ("credit 2 at start", {"CINIT": 2}), ("list 12", {"LMAX": 12}), ("store 3", {"MCAP": 3}), ("4 right-movers", {"KMOV": 4})):
    lapc2.CMAX = 7; lapc2.PATL = True; lapc2.SMAX = 1; lapc2.CINIT = 0; lapc2.LMAX = 10; lapc2.MCAP = 2; lapc2.KMOV = 3
    for k, v in kw.items():
        setattr(lapc2, k, v)
    t0 = time.time(); ok = 0; nor = 0
    for hs, gz in rings:
        good = lapc2.origins(hs, gz)
        ok += 1 if good else 0; nor += len(good)
    print("a=%d b=%d, %-28s: rings %d, with a lap %d, origins %.1f of %d  (%.0f s)" % (a, b, name, count, ok, nor / count, a, time.time() - t0))
