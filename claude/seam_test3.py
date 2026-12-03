"""Universal seams of the loan model, tested on real tokens.
Random tight block-free rings with b >= a (3 | b, even sum of h, b >= 12): find a universal seam of the list
(file of lapxdfa3) in the cyclic word, cut the ring there, search a lap with a loan from exactly that origin
(lapx3.search), replay it on the real lift.  A failure would contradict the universality of the seam.
usage: seam_test3.py seamfile a count seed [bmode=0] [BMOD=0]     bmode 0: b = a; 1: any b >= a; BMOD = b mod 3"""
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapx3
H = lapx3.H; G = lapx3.G
seamfile = sys.argv[1]; a = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
bmode = int(sys.argv[5]) if len(sys.argv) > 5 else 0
BMOD = int(sys.argv[6]) if len(sys.argv) > 6 else 0
seams = {}
for line in open(seamfile, encoding="utf-8"):
    p = line.split()
    if p:
        seams.setdefault(len(p[0]), {})[p[0]] = int(p[1])
made = 0; withseam = 0; okc = 0; fails = 0
while made < count:
    w = [rng.randrange(6)]
    while len(w) < a:
        c = rng.randrange(6)
        if G[c] <= H[w[-1]] <= G[c] + H[c]:
            w.append(c)
    if not (G[w[0]] <= H[w[-1]] <= G[w[0]] + H[w[0]]):
        continue
    if any(G[w[(i + 1) % a]] == 0 and G[w[(i + 2) % a]] == 0 and H[w[i]] == H[w[(i + 1) % a]] == H[w[(i + 2) % a]] for i in range(a)):
        continue
    b = sum(G[c] for c in w)
    if b % 3 != BMOD or b < 12 or sum((H[c] - b) % 3 for c in w) % 2 or b < a or (bmode == 0 and b != a):
        continue
    made += 1
    s2 = "".join(map(str, w)) * 2
    found = None
    for L in sorted(seams):
        if L >= a:
            break
        for i in range(a):
            f = s2[i:i + L]
            if f in seams[L]:
                found = (i, L, seams[L][f]); break
        if found:
            break
    if not found:
        continue
    withseam += 1
    i, L, LS = found
    k0 = (i + LS) % a                      # reading index of the first letter of the lap
    hh = [H[w[a - 1 - r]] for r in range(a)]
    gg = [G[w[a - 1 - r]] for r in range(a)]
    o = (a - 1 - k0) % a
    ops = lapx3.search(hh, gg, o, 5, 3)
    if ops is None:
        fails += 1
        print("   FAIL: no schedule from the seam:", " ".join("%d;%d" % (H[c], G[c]) for c in w), "seam at", i, "length", L, "cut", LS)
        continue
    R = lapx3.replay(hh, gg, o, ops)
    psi = sum((x - b) % 3 for x in hh)
    if R.moves != (a * b - sum(hh) + psi) // 3 or 2 * R.typea != psi:
        fails += 1
        print("   FAIL: wrong count")
        continue
    okc += 1
print("a=%d: rings %d, with a universal seam %d, sorted on real tokens from the seam in a*b/3 moves %d, failures %d" % (a, made, withseam, okc, fails))
