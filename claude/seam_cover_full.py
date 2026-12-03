"""Coverage of tight rings by universal seams (full alphabet).
seams_all.txt: one seam factor per line as digits 0..5 (letter = (h-1)*3+g), in reading order (sigma then u).
For all cyclic tight block-free words with a right-movers and even sum of h (optionally balanced, sum g = a):
does the word contain a seam factor cyclically?   usage: seam_cover_full.py a [balanced=1] [show=8]"""
import sys, itertools
a = int(sys.argv[1]); bal = int(sys.argv[2]) if len(sys.argv) > 2 else 1; show = int(sys.argv[3]) if len(sys.argv) > 3 else 8
seams = set(l.strip() for l in open("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/seams_all.txt", encoding="utf-8") if l.strip())
# minimal ones
ms = []
for f in sorted(seams, key=len):
    if not any(m in f for m in ms):
        ms.append(f)
print("seam factors %d, minimal %d, lengths %s" % (len(seams), len(ms), sorted(set(len(m) for m in ms))))
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(prev, cur):
    return G[cur] <= H[prev] <= G[cur] + H[cur]
total = 0; covered = 0; shown = 0
def gen(prefix):
    if len(prefix) == a:
        yield prefix
        return
    for l in range(6):
        if prefix and not tight(prefix[-1], l):
            continue
        yield from gen(prefix + [l])
for w in gen([]):
    if not tight(w[-1], w[0]):
        continue
    if sum(H[l] for l in w) % 2 or sum(G[l] for l in w) % 3:
        continue
    if bal and sum(G[l] for l in w) != a:
        continue
    # block-free
    if any(G[w[(i + 1) % a]] == 0 and G[w[(i + 2) % a]] == 0 and H[w[i]] == H[w[(i + 1) % a]] == H[w[(i + 2) % a]] for i in range(a)):
        continue
    if min(w[i:] + w[:i] for i in range(a)) != w:
        continue
    total += 1
    s2 = "".join(map(str, w)) * 3
    if any(m in s2 for m in ms):
        covered += 1
    elif shown < show:
        shown += 1
        print("   no seam: " + " ".join("%d;%d" % (H[l], G[l]) for l in w))
print("a=%d balanced=%d: rings %d, containing a universal seam %d, not %d" % (a, bal, total, covered, total - covered))
