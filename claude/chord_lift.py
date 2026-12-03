"""Minimal lifts of rho_b * (i j): right codes and left codes of the two moved tokens, for every admissible
typing of the tokens between them.   usage: chord_lift.py n i j"""
import itertools
import sys
n = int(sys.argv[1]); i = int(sys.argv[2]); j = int(sys.argv[3]); b = n // 2; a = n - b
w = list(range(n)); w[i], w[j] = j, i
arr = [(w[p] + b) % n for p in range(n)]
e = [(arr[p] - p) % n for p in range(n)]
K = sum(e) // n
order = sorted(range(n), key=lambda p: -e[p])
thr = e[order[K - 1]]
forced = [p for p in range(n) if e[p] > thr]
ties = [p for p in range(n) if e[p] == thr]
need = K - len(forced)
print("n=%d b=%d transposition (%d %d): left-movers K=%d, forced %s, %d of the %d tied tokens are left-movers" % (n, b, i, j, K, forced, need, len(ties)))
def codes(left):
    t = [p + e[p] - (n if p in left else 0) for p in range(n)]
    T = lambda q: t[q % n] + n * (q // n)
    rc = [sum(1 for q in range(p + 1, p + 3 * n) if T(q) < T(p)) for p in range(n)]
    lc = [sum(1 for q in range(p - 3 * n, p) if T(q) > T(p)) for p in range(n)]
    return rc, lc, sum(rc)
seen = {}
inside = [p for p in ties if i < p < j]
outside = [p for p in ties if not (i < p < j)]
# typings: choose how many inside tokens are left-movers and take them as the leftmost ones / rightmost ones
for k_in in range(0, min(len(inside), need) + 1):
    if need - k_in > len(outside):
        continue
    for side in ("left", "right"):
        ins = inside[:k_in] if side == "left" else inside[len(inside) - k_in:]
        left = set(forced) | set(ins) | set(outside[:need - k_in])
        rc, lc, L = codes(left)
        typ = "".join("L" if p in left else "R" for p in range(n))
        print("  inside left-movers %d (%s): length %d;  token %d: right code %d, left code %d;  token %d: right code %d, left code %d   %s" % (k_in, side, L, i, rc[i], lc[i], j, rc[j], lc[j], typ[i:j + 1]))
