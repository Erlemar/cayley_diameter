"""Check of universal seams from lapgame4: random rings that contain a seam, cut at the seam, ring-level search
with real replay (lapc3).  Every such ring must have a replayed lap from that cut.
usage: seam_test4.py seamfile bmod count seed [midmin=6] [midmax=14]"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3
seamfile = sys.argv[1]; bmod = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
midmin = int(sys.argv[5]) if len(sys.argv) > 5 else 6
midmax = int(sys.argv[6]) if len(sys.argv) > 6 else 14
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
    L = rng.randint(midmin, midmax)
    # random middle: tight after sigma, tight before u, total gap = bmod modulo 3
    for attempt in range(2000):
        mid = []
        prev = sg[-1]
        ok = True
        for i in range(L):
            cands = [c for c in range(6) if tight(prev, c)]
            c = rng.choice(cands); mid.append(c); prev = c
        if not tight(prev, u[0]):
            continue
        word = sg + mid + u
        b = sum(G[c] for c in word)
        if b % 3 != bmod or b < 14:
            continue
        break
    else:
        continue
    hs = [H[c] for c in word]; gz = [G[c] for c in word]
    good = lapc3.origins(hs, gz, only=[0])
    done += 1; sizes.append((len(word), b))
    if not good:
        fails += 1
        if fails <= 5:
            print("NO LAP: seam %s|%s ring %s" % ("".join(map(str, u)), "".join(map(str, sg)), " ".join("%d;%d" % (x, y) for x, y in zip(hs, gz))))
print("seams in file %d; rings tested %d (a from %d to %d, b from %d to %d); without a replayed lap from the seam: %d  (%.0f s)" % (
    len(seams), done, min(s[0] for s in sizes), max(s[0] for s in sizes), min(s[1] for s in sizes), max(s[1] for s in sizes), fails, time.time() - t0))
