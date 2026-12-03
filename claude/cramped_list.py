"""Print rings with m periods of the cramped pattern C L B A and k further right-movers ("h0 g0 h1 g1 ...").
usage: cramped_list.py m k [maxrings] [bmin]"""
import itertools, sys
m = int(sys.argv[1]); k = int(sys.argv[2]); maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 50
bmin = int(sys.argv[4]) if len(sys.argv) > 4 else 0
a = 3 * m + k
pre_h = [1, 2, 2] * m; pre_g = [1, 0, 0] * m
cnt = 0
for hk in itertools.product((1, 2), repeat=k):
    h = pre_h + list(hk)
    if sum(h) % 2:
        continue
    rngs = [range(max(0, h[(i + 1) % a] - h[i]), h[(i + 1) % a] + 1) for i in range(3 * m - 1, a)]
    for gk in itertools.product(*rngs):
        g = pre_g[:3 * m - 1] + list(gk)
        if any(not (max(0, h[(i + 1) % a] - h[i]) <= g[i] <= h[(i + 1) % a]) for i in range(a)):
            continue
        if sum(g) % 3 or sum(g) < bmin:
            continue
        print(" ".join("%d %d" % (h[i], g[i]) for i in range(a)))
        cnt += 1
        if cnt >= maxr:
            sys.exit()
