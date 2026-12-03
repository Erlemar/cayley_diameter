"""Exact distance of rho_b * (q commuting adjacent swaps) for every cyclic gap pattern.
usage: gap_patterns.py n b q maxnodes
prints one line per pattern (up to rotation and reversal): gaps, residues of gaps mod 3, d - f(L)"""
import itertools
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
from swap_law import run


def patterns(n, q):
    seen = set()
    def comps(total, parts):
        if parts == 1:
            if total >= 2:
                yield (total,)
            return
        for first in range(2, total - 2 * (parts - 1) + 1):
            for rest in comps(total - first, parts - 1):
                yield (first,) + rest
    for g in comps(n, q):
        variants = []
        for s in range(q):
            r = g[s:] + g[:s]
            variants.append(r)
            variants.append(tuple(reversed(r)))
        c = min(variants)
        if c not in seen:
            seen.add(c)
            yield c


def main():
    n, b, q, maxnodes = (int(v) for v in sys.argv[1:5])
    a = n - b; ab = a * b; L = ab - q
    fL = (L + 2 * (L % 3)) // 3
    D = ((n * n) // 4 + 4) // 3
    tally = {}
    for g in patterns(n, q):
        P = [0]
        for v in g[:-1]:
            P.append(P[-1] + v)
        sig = list(range(n))
        for p in P:
            r = (p + 1) % n
            sig[p], sig[r] = sig[r], sig[p]
        x = [(sig[p] + b) % n for p in range(n)]
        d = None; T = fL; undecided = False
        while T <= D + 2:
            res, nodes = run(n, T, x, maxnodes)
            if res == "FOUND":
                d = T
                break
            if res != "EXHAUSTED":
                undecided = True      # node limit: d > T not proved, keep going for an upper bound
            T += 2
        cls = tuple(sorted(p % 3 for p in P))
        if d is None:
            key = "limit"
        elif undecided:
            key = "<=%d" % (d - fL)
        else:
            key = d - fL
        tally[key] = tally.get(key, 0) + 1
        print("gaps=%s classes=%s d=%s excess=%s" % (g, cls, d, key), flush=True)
    print("n=%d b=%d q=%d f(L)=%d D=%d  patterns by excess: %s" % (n, b, q, fL, D, tally))


if __name__ == "__main__":
    main()
