"""Colour game for a typed word (right-jump world).
Particles = right-movers in cyclic order.  colour = number of left-movers before the particle, mod 3.
need = code mod 3 (taken from the R<delta> entries: code = K - delta).
free move  T: three cyclically consecutive particles of equal colour: colour + 1, need - 1
paid move  P: two cyclically consecutive particles: colour + 2, need - 2          (cost 2)
Least cost to reach need = 0 everywhere, by Dijkstra over colour vectors.
usage: color_game.py typed_all_output.txt   -> compares with the measured W of every lift"""
import sys, heapq, collections

def solve(col, need):
    a = len(col)
    start = (tuple(col), tuple(need))
    dist = {start: 0}; pq = [(0, start)]
    while pq:
        d, st = heapq.heappop(pq)
        if d > dist[st]:
            continue
        c, nd = st
        if not any(nd):
            return d
        for i in range(a):
            j, k = (i + 1) % a, (i + 2) % a
            if a >= 3 and c[i] == c[j] == c[k]:
                c2 = list(c); n2 = list(nd)
                for q in (i, j, k):
                    c2[q] = (c2[q] + 1) % 3; n2[q] = (n2[q] - 1) % 3
                s2 = (tuple(c2), tuple(n2))
                if d < dist.get(s2, 1 << 30):
                    dist[s2] = d; heapq.heappush(pq, (d, s2))
            if a >= 2:
                c2 = list(c); n2 = list(nd)
                for q in (i, j):
                    c2[q] = (c2[q] + 2) % 3; n2[q] = (n2[q] - 2) % 3
                s2 = (tuple(c2), tuple(n2))
                if d + 2 < dist.get(s2, 1 << 30):
                    dist[s2] = d + 2; heapq.heappush(pq, (d + 2, s2))
    return None

def main():
    tab = collections.Counter()
    for line in open(sys.argv[1], encoding="utf-8"):
        p = line.split()
        if not p or not p[-1].startswith("W="):
            continue
        Wv = int(p[-1][2:]); toks = p[:-1]
        K = sum(1 for t in toks if t[0] == "L")
        col = []; need = []; nl = 0; bad = False
        for t in toks:
            if t[0] == "L":
                nl += 1
                if int(t[1:]) != 0:
                    bad = True
            else:
                col.append(nl % 3); need.append((K - int(t[1:])) % 3)
        if bad:
            tab[("skip", Wv)] += 1; continue
        tab[(solve(col, need), Wv)] += 1
    for k in sorted(tab, key=str):
        print("colour game cost %s, measured W %s : %d lifts" % (k[0], k[1], tab[k]))

if __name__ == "__main__":
    main()
