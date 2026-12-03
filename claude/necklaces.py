"""Tight primitive necklaces over the six letters.  usage: necklaces.py maxlen [parts=1] [part=0]"""
import itertools, sys
maxlen = int(sys.argv[1]); parts = int(sys.argv[2]) if len(sys.argv) > 2 else 1; part = int(sys.argv[3]) if len(sys.argv) > 3 else 0
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(p, c): return G[c] <= H[p] <= G[c] + H[c]
out = []
for L in range(1, maxlen + 1):
    def gen(w):
        if len(w) == L:
            if not tight(w[-1], w[0]): return
            s = "".join(map(str, w))
            if any(s == s[:d] * (L // d) for d in range(1, L) if L % d == 0): return
            if s != min(s[i:] + s[:i] for i in range(L)): return
            out.append(s); return
        for c in range(6):
            if not w or tight(w[-1], c): gen(w + [c])
    gen([])
print(",".join(out[part::parts]))
