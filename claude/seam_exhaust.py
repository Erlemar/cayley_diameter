"""Exhaustive check of sampled universal seams against the ring-level search with replay.

For each sampled seam (sigma | u) of the list, every tight block-free middle x up to a given length is taken;
if the ring u x sigma has 3 | b, b >= 12 and even sum of h, a lap with a loan is searched from exactly the seam
origin (lapx3.search) and replayed on real tokens.  A ring without a schedule would contradict the universality
computed by lapxdfa3.exe.
usage: seam_exhaust.py seamfile nseams maxmid seed"""
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx3
H = lapx3.H; G = lapx3.G
seamfile = sys.argv[1]; nseams = int(sys.argv[2]); maxmid = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
seams = []
for line in open(seamfile, encoding="utf-8"):
    p = line.split()
    if p:
        seams.append((p[0], int(p[1])))
sample = rng.sample(seams, min(nseams, len(seams)))
def tight(p, c):
    return G[c] <= H[p] <= G[c] + H[c]
def blk(x, y, z):
    return G[y] == 0 and G[z] == 0 and H[x] == H[y] == H[z]
tested = 0; fails = 0; skipped = 0
for f, LS in sample:
    sigma = [int(c) for c in f[:LS]]; u = [int(c) for c in f[LS:]]
    def rec(x):
        global tested, fails, skipped
        w = u + x + sigma
        ok = all(tight(w[i], w[i + 1]) for i in range(len(w) - 1)) and not any(blk(w[i], w[i + 1], w[i + 2]) for i in range(len(w) - 2))
        if not ok:
            return
        a = len(w); b = sum(G[c] for c in w)
        if b % 3 == 0 and b >= 12 and sum(H[c] for c in w) % 2 == 0 and b >= a:
            # the ring read from the first letter of u; reading index k <-> right-mover a - 1 - k
            hh = [H[w[a - 1 - r]] for r in range(a)]; gg = [G[w[a - 1 - r]] for r in range(a)]
            o = a - 1
            ops = lapx3.search(hh, gg, o, 5, 3)
            tested += 1
            if ops is None:
                fails += 1
                print("   FAIL:", " ".join("%d;%d" % (H[c], G[c]) for c in w), " seam", f, LS)
            else:
                L = lapx3.replay(hh, gg, o, ops)
                if 3 * L.moves != a * b:
                    fails += 1
                    print("   FAIL (count)")
        else:
            skipped += 1
        if len(x) < maxmid:
            for c in range(6):
                rec(x + [c])
    rec([])
print("seams sampled %d, middles up to %d letters: rings tested %d (others not admissible: %d), failures %d" % (len(sample), maxmid, tested, skipped, fails))
