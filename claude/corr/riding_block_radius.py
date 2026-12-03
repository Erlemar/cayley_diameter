"""Test of a proposed induction rule: "a parent with a straight block of 3a labels sorts within B_n by a word
that never breaks the block".  States: (line of the m other tokens read from just after the block, site of the
block).  Moves and costs: a child letter away from the block (1); a letter whose pivot passes the block inside its
window (a + 1); a single token passing the block (a).  Dijkstra from the sorted state; all moves are invertible.
usage: riding_block_radius.py m a"""
import sys, heapq
m, a = int(sys.argv[1]), int(sys.argv[2]); B = 3 * a; n = m + B
Bn = ((n * n) // 4 + 4) // 3
def nbrs(line, blk):
    out = []
    for i in range(m - 3):
        w = line[i:i + 4]
        out.append((line[:i] + w[1:] + w[:1] + line[i + 4:], blk, 1))
        out.append((line[:i] + w[3:] + w[:3] + line[i + 4:], blk, 1))
    for k in range(3):
        # positive: pivot line[m-1-k] passes line[m-k:], the block, line[0:3-k]
        out.append((line[:3 - k] + (line[m - 1 - k],) + line[3 - k:m - 1 - k] + line[m - k:], (blk - 1) % n, a + 1))
        # negative: pivot line[2-k] passes line[0:2-k] leftwards, the block, line[m-1-k:]  (inverse shape)
        out.append((line[:2 - k] + line[3 - k:m - 1 - k] + (line[2 - k],) + line[m - 1 - k:], (blk + 1) % n, a + 1))
    out.append(((line[m - 1],) + line[:m - 1], (blk - 1) % n, a))
    out.append((line[1:] + (line[0],), (blk + 1) % n, a))
    return out
start = (tuple(range(m)), 0)
dist = {start: 0}; pq = [(0, start)]
while pq:
    d, st = heapq.heappop(pq)
    if dist[st] < d: continue
    for l2, b2, c in nbrs(*st):
        s2 = (l2, b2)
        if dist.get(s2, 1 << 30) > d + c:
            dist[s2] = d + c; heapq.heappush(pq, (d + c, s2))
import math
full = math.factorial(m) * n
mx = max(dist.values()); hist = {}
for v in dist.values(): hist[v] = hist.get(v, 0) + 1
worst = [s for s, v in dist.items() if v == mx][:3]
print("m %d block %d n %d: states %d of %d, block-preserving radius %d, B_n %d, states above B_n: %d" % (m, B, n, len(dist), full, mx, Bn, sum(c for v, c in hist.items() if v > Bn)))
print("worst examples (line after the block, block site): %s" % worst)
