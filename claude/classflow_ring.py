"""Class flow of the minimal lift of periodic tight rings w^m (3 | n): Phi_k = right-mover crossings of cuts = k mod 3.
Waste needed by class flow alone: 3*max Phi - L.  usage: classflow_ring.py amax_base m1,m2,..."""
import sys, itertools
letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]
def tight(prev, cur):
    return cur[1] <= prev[0] <= cur[1] + cur[0]
def flows(w):
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append(w[k][0]); seq.extend([0] * w[k][1])
    phi = [0, 0, 0]
    for p, h in enumerate(seq):
        if h:
            for c in range(p, p + b - h):
                phi[c % 3] += 1          # cut c lies between positions c and c+1 (n divisible by 3)
    return phi
amax = int(sys.argv[1]); ms = [int(x) for x in sys.argv[2].split(",")]
rows = []
for a0 in range(1, amax + 1):
    for w in itertools.product(letters, repeat=a0):
        if not all(tight(w[i - 1], w[i]) for i in range(a0)):
            continue
        if min(w[i:] + w[:i] for i in range(a0)) != w or any(w == w[:d] * (a0 // d) for d in range(1, a0) if a0 % d == 0):
            continue
        b0 = sum(g for h, g in w); e0 = sum(h for h, g in w)
        if b0 == 0 or abs(a0 - b0) > 1:
            continue
        res = []
        for m in ms:
            if (m * (a0 + b0)) % 3:
                res.append(None); continue
            ww = w * m; phi = flows(ww); L = sum(phi); e = e0 * m
            res.append((3 * max(phi) - L, e))
        if any(r is not None for r in res):
            rows.append((max((r[0] / r[1]) for r in res if r is not None), ",".join("%d%d" % (h, g) for h, g in w), a0, b0, res))
rows.sort(key=lambda r: -r[0])
print("base rings:", len(rows), " columns: (class-flow waste, e) for m =", ms)
for r in rows[:14]:
    print("  %.3f  (%s) a0=%d b0=%d  %s" % (r[0], r[1], r[2], r[3], r[4]))
