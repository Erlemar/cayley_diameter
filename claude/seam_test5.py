"""As seam_test4.py, for the seams of lapstrat2 (deterministic strategy): the ring-level model is lapc3 without
offset caps (the compressed model has none).  usage: seam_test5.py seamfile bmod count seed"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3
lapc3.OMAX = 60; lapc3.OMIN = -60; lapc3.PATL = True; lapc3.SMAX = 1; lapc3.LMAX = 9; lapc3.MCAP = 1; lapc3.CMAX = 5; lapc3.CINIT = 3; lapc3.KMOV = 3
seamfile = sys.argv[1]; bmod = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(p, c):
    return G[c] <= H[p] <= G[c] + H[c]
seams = []
for line in open(seamfile, encoding="utf-8"):
    w, ls = line.split()
    seams.append(([int(ch) for ch in w], int(ls)))
t0 = time.time(); done = 0; fails = 0; sizes = []
while done < count:
    w, ls = rng.choice(seams)
    u = w[:ls]; sg = w[ls:]
    L = rng.randint(6, 16)
    word = None
    for attempt in range(3000):
        mid = []; prev = sg[-1]
        for i in range(L):
            c = rng.choice([c for c in range(6) if tight(prev, c)]); mid.append(c); prev = c
        if not tight(prev, u[0]):
            continue
        cand = sg + mid + u
        b = sum(G[c] for c in cand)
        if b % 3 != bmod or b < 14:
            continue
        word = cand; break
    if word is None:
        continue
    hs = [H[c] for c in word]; gz = [G[c] for c in word]
    good = lapc3.origins(hs, gz, only=[0])
    done += 1; sizes.append((len(word), sum(gz)))
    if not good:
        fails += 1
        if fails <= 5:
            print("NO LAP: seam %s|%s ring %s" % ("".join(map(str, u)), "".join(map(str, sg)), " ".join("%d;%d" % (x, y) for x, y in zip(hs, gz))))
print("seams in file %d; rings tested %d (a from %d to %d, b from %d to %d); without a replayed lap from the seam: %d  (%.0f s)" % (
    len(seams), done, min(s[0] for s in sizes), max(s[0] for s in sizes), min(s[1] for s in sizes), max(s[1] for s in sizes), fails, time.time() - t0))
