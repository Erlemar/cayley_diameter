"""Alternating matching p(i) = i + n/2 + (-1)^i on the exact-code lap search, over lifts in which some swapped
pairs are typed LL and as many are typed RR.   usage: alt_lapc.py n maxpairs [maxlifts]"""
import itertools
import sys
import time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc
n = int(sys.argv[1]); maxp = int(sys.argv[2]); maxl = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
b = n // 2; a = n - b
arr = [((p ^ 1) + b) % n for p in range(n)]
e = [(arr[p] - p) % n for p in range(n)]
Lmin, K = lapc.lift_min_length(arr)
X = (n * n) // 4
E = X - Lmin
delta = {0: 3, 1: 2, 2: 4}[X % 3]
print("n=%d: least lift length %d, X=%d, deficit E=%d, budget for the waste E + delta = %d" % (n, Lmin, X, E, E + delta))
pairs = [(2 * i, 2 * i + 1) for i in range(n // 2)]
# minimal typing: in each pair the token with the larger displacement is the left-mover
best = None; tried = 0; t0 = time.time()
for k in range(maxp + 1):
    for LL in itertools.combinations(range(len(pairs)), k):
        for RR in itertools.combinations([i for i in range(len(pairs)) if i not in LL], k):
            if tried >= maxl:
                break
            tried += 1
            left = set()
            for i, (p, q) in enumerate(pairs):
                if i in LL:
                    left.update((p, q))
                elif i in RR:
                    pass
                else:
                    left.add(p if e[p] > e[q] else q)
            t = [p + e[p] - (n if p in left else 0) for p in range(n)]
            l = sum(lapc.codes_of(t))
            room = E + delta - (l - Lmin)
            if room < 0:
                continue
            for lj in (False, True):
                lapc.ALLOW_LEFT = lj
                for wm in range(0, room // 2 + 1):
                    if best is not None and (l - Lmin) + 2 * wm >= best[0]:
                        break
                    good = lapc.solve(t, wm)
                    if good:
                        Wst = (l - Lmin) + 2 * good[0][2]
                        if best is None or Wst < best[0]:
                            best = (Wst, k, LL, RR, lj, good[0])
                        break
print("lifts tried %d (up to %d pairs retyped each way), %.0f s" % (tried, maxp, time.time() - t0))
if best:
    Wst, k, LL, RR, lj, g = best
    print("best waste found: %d  (pairs typed LL %s, RR %s, left jumps %s, origin %d, moves %d);  d <= %d, bound D(n) = %d" % (Wst, list(LL), list(RR), lj, g[0], g[1], g[1], (X + 4) // 3))
else:
    print("no lap found within the budget")
