"""All tight block-free ring words (necklaces, reading order) with a right-movers and b left-movers, 3 | b,
even sum of the needs (h - b) mod 3.   usage: ring_enum.py a b outfile"""
import sys
a = int(sys.argv[1]); b = int(sys.argv[2])
ALLOWBLK = len(sys.argv) > 4 and sys.argv[4] == "1"
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(p, c):
    return G[c] <= H[p] <= G[c] + H[c]
def blk(x, y, z):
    return (not ALLOWBLK) and G[y] == 0 and G[z] == 0 and H[x] == H[y] == H[z]
out = []
w = [0] * a
def rec(k, sg):
    if sg > b or sg + 2 * (a - k) < b:
        return
    if k == a:
        if sg != b or not tight(w[a - 1], w[0]):
            return
        if any(blk(w[i], w[(i + 1) % a], w[(i + 2) % a]) for i in range(a)):
            return
        if sum((H[c] - b) % 3 for c in w) % 2:
            return
        t = tuple(w)
        if any(t[r:] + t[:r] < t for r in range(1, a)):
            return
        out.append(" ".join("%d;%d" % (H[c], G[c]) for c in w))
        return
    for c in range(6):
        if k > 0 and (not tight(w[k - 1], c) or c < w[0]):
            continue
        if k >= 2 and blk(w[k - 2], w[k - 1], c):
            continue
        w[k] = c
        rec(k + 1, sg + G[c])
rec(0, 0)
open(sys.argv[3], "w", encoding="utf-8").write("\n".join(out) + "\n")
print("a=%d b=%d: %d rings" % (a, b, len(out)))
