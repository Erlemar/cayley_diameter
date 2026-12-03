"""decode ranks of flagged states: usage decode_viol.py N file.txt [max]
prints the permutation, e-vector, K, L, admissible interval, and dihedral/inversion orbit count"""
import sys
from math import factorial

def unrank(r, n):
    avail = list(range(n)); out = []
    for i in range(n):
        f = factorial(n - 1 - i); d = r // f; r -= d * f
        out.append(avail.pop(d))
    return out

def lift_data(arr):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    order = sorted(range(n), key=lambda p: -e[p])
    d = [0] * n
    for t, p in enumerate(order):
        d[p] = e[p] - n if t < K else e[p]
    L = 0
    for i in range(n):
        ti = i + d[i]
        for j in range(i + 1, n):
            tj = j + d[j]
            L += (tj < ti) + (tj - n > ti)
    se = sorted(e, reverse=True)
    lo = se[K] if K < n else 0
    hi = se[K - 1] if K > 0 else n
    return e, K, L, lo, hi, d

def canon(arr):
    n = len(arr); best = None
    def variants(a):
        inv = [0] * n
        for i, v in enumerate(a): inv[v] = i
        for base in (a, inv):
            for refl in (0, 1):
                b = base if not refl else [(-base[(-i) % n]) % n for i in range(n)]
                for s in range(n):
                    yield tuple((b[(i + s) % n] - s) % n for i in range(n))
    for v in variants(arr):
        if best is None or v < best: best = v
    return best

def main():
    n = int(sys.argv[1]); mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
    ranks = [int(l) for l in open(sys.argv[2], encoding="utf-8") if l.strip()]
    orbits = {}
    for r in ranks:
        arr = unrank(r, n)
        orbits.setdefault(canon(arr), []).append(arr)
    print("states", len(ranks), "orbits under rotation-conjugation, reflection, inversion:", len(orbits))
    for k, (c, members) in enumerate(sorted(orbits.items())):
        if k >= mx: break
        arr = list(c)
        e, K, L, lo, hi, d = lift_data(arr)
        print("orbit size", len(members), "rep", arr)
        print("   e =", e, "K =", K, "L =", L, "admissible b in [%d,%d]" % (lo, hi))
        print("   lift displacement =", d)
        for b in range(lo, hi + 1):
            sig = [(arr[p] - b) % n for p in range(n)]
            print("   b=%d a=%d ab=%d bumps=%d sigma=rho_b^-1 x: %s" % (b, n - b, b * (n - b), b * (n - b) - L, sig))

if __name__ == "__main__":
    main()
