"""Balanced-ish tight rings: m periods of the cramped pattern C L B A followed by r roomy right-movers (h = 2,
gap 2), all junction gaps tried.  Prints rings "h0 g0 h1 g1 ..." with 3 | b and even sum of h.
usage: cramped_bal.py m r [maxrings]"""
import itertools, sys
m = int(sys.argv[1]); r = int(sys.argv[2]); maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 20
a = 3 * m + r
h = [1, 2, 2] * m + [2] * r
cnt = 0
# gaps: cramped interior fixed (1,0,0,...), roomy interior 2; free: the gap after the last cramped car and after the last roomy car
for g1 in range(0, 3):
    for g2 in range(0, 3):
        for last2 in range(0, 3):
            g = [1, 0, 0] * m + [2] * r
            g[3 * m - 1] = g1          # after the last cramped right-mover (before the first roomy one)
            g[a - 1] = g2              # after the last roomy right-mover (before the first cramped one)
            if r >= 2:
                g[a - 2] = last2
            if any(not (max(0, h[(i + 1) % a] - h[i]) <= g[i] <= h[(i + 1) % a]) for i in range(a)):
                continue
            if sum(g) % 3 or sum(h) % 2:
                continue
            print(" ".join("%d %d" % (h[i], g[i]) for i in range(a)))
            cnt += 1
            if cnt >= maxr:
                sys.exit()
