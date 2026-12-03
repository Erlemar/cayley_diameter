"""lapc3 (ring level, real replay) in the parameters of the game runs.  usage: test_c8.py a b count seed"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3, lapx3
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
t0 = time.time(); ok = 0; nor = 0
for _ in range(count):
    hs, gz = ring(rng)
    good = lapc3.origins(hs, gz)
    ok += 1 if good else 0; nor += len(good)
print("a=%d b=%d: rings %d, with a replayed lap %d, origins %.1f of %d  (%.0f s)" % (a, b, count, ok, nor / count, a, time.time() - t0))
