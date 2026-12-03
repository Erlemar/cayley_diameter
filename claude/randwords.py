"""Random tight cyclic words (digits of letter indices).  usage: randwords.py count minlen maxlen seed"""
import random, sys
count = int(sys.argv[1]); lo = int(sys.argv[2]); hi = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(p, c): return G[c] <= H[p] <= G[c] + H[c]
out = []
while len(out) < count:
    L = rng.randint(lo, hi); w = [rng.randrange(6)]
    while len(w) < L:
        c = rng.randrange(6)
        if tight(w[-1], c): w.append(c)
    if tight(w[-1], w[0]): out.append("".join(map(str, w)))
print(",".join(out))
