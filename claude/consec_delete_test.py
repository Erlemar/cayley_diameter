"""Test of a monotonicity conjecture: deleting three consecutive right-movers (or left-movers) of a minimal lift
does not lower the waste.

For y in S_n, every minimal binary lift, and every triple of cyclically consecutive right-movers (consecutive among
the right-movers, other tokens may stand between them) or left-movers:
   Lam  = number of crossings of the three tokens in the lift (pairs inside the triple counted once),
   z    = y with the three tokens deleted, closed up so that the restricted lift is a lift of z,
   loss = W(y) - W(z) - (L(restricted lift) - L(z)) = 3 (d(y) - d(z)) - Lam.
loss <= 0 means: the three tokens can be added to z at the price of their own crossings.

usage: consec_delete_test.py n samples seed [k_transpositions]
"""
import itertools
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def afflen_pairs(t, n):
    """lifted targets t[p]; returns total length and, for each token, the number of crossings it is in"""
    tot = 0
    per = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            D = t[i] - t[j]
            if D > 0:
                c = (D - 1) // n + 1
            elif D < 0:
                c = (-D - 1) // n
            else:
                c = 0
            tot += c
            per[i] += c
            per[j] += c
    return tot, per


def cross_between(t, n, i, j):
    D = t[i] - t[j] if i < j else t[j] - t[i]
    if D > 0:
        return (D - 1) // n + 1
    if D < 0:
        return (-D - 1) // n
    return 0


def min_lifts(arr):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    best = None
    out = []
    for left in itertools.combinations(range(n), K):
        ls = set(left)
        t = [p + e[p] - (n if p in ls else 0) for p in range(n)]
        l, per = afflen_pairs(t, n)
        if best is None or l < best:
            best = l
            out = [(ls, t, per)]
        elif l == best:
            out.append((ls, t, per))
    return best, out


def delete_lift(t, n, R):
    """delete the tokens at positions R from the lift (lifted targets t).  Returns the permutation z of size
    n - 3 obtained from the restricted lift, and the length of the restricted lift."""
    m = n - len(R)
    Rs = sorted(R)
    # lifted start positions of the deleted tokens: p + n k ; lifted targets: t[p] + n k
    del_pos = sorted(Rs)
    del_tgt = sorted(t[p] % n for p in Rs)
    def newpos(x):          # x a lifted position not deleted
        k, r = divmod(x, n)
        return r - sum(1 for d in del_pos if d < r) + m * k
    def newtgt(x):
        k, r = divmod(x, n)
        return r - sum(1 for d in del_tgt if d < r) + m * k
    keep = [p for p in range(n) if p not in R]
    t2 = [0] * m
    for p in keep:
        t2[newpos(p)] = newtgt(t[p])
    z = [v % m for v in t2]
    # the restricted lift in the new coordinates: check it is a bijection and compute its length
    l2, _ = afflen_pairs(t2, m)
    return z, l2, t2


def main():
    n, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ktr = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    dm = np.memmap("%s/dist_n%d.bin" % (S, n - 3), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    hist = {}
    feats = {}
    per_y_best = {}
    shown = 0
    for _ in range(samples):
        b = rng.choice([n // 2, (n + 1) // 2])
        pi = list(range(n))
        for _k in range(ktr):
            i, j = rng.sample(range(n), 2)
            pi[i], pi[j] = pi[j], pi[i]
        arr = [(pi[x] + b) % n for x in range(n)]
        L, lifts = min_lifts(arr)
        d = int(dn[gg.rank_of(arr)])
        best = None
        for ls, t, per in lifts[:30]:
            for side in ("R", "L"):
                toks = [p for p in range(n) if (p in ls) == (side == "L")]
                if len(toks) < 3:
                    continue
                for i0 in range(len(toks)):
                    R = [toks[i0], toks[(i0 + 1) % len(toks)], toks[(i0 + 2) % len(toks)]]
                    inside = cross_between(t, n, min(R[0], R[1]), max(R[0], R[1])) + \
                        cross_between(t, n, min(R[1], R[2]), max(R[1], R[2])) + \
                        cross_between(t, n, min(R[0], R[2]), max(R[0], R[2]))
                    lam = per[R[0]] + per[R[1]] + per[R[2]] - inside
                    z, l2, t2 = delete_lift(t, n, set(R))
                    if sorted(z) != list(range(n - 3)):
                        continue
                    if l2 != L - lam:
                        hist["lift mismatch"] = hist.get("lift mismatch", 0) + 1
                        continue
                    dz = int(dm[gg.rank_of(z)])
                    loss = 3 * (d - dz) - lam
                    hist[loss] = hist.get(loss, 0) + 1
                    # features: numbers of other-type tokens between the three (mod 3), crossing counts mod 3
                    g1 = sum(1 for q in range(R[0] + 1, R[0] + ((R[1] - R[0]) % n)) if ((q % n) in ls) != (side == 'L'))
                    g2 = sum(1 for q in range(R[1] + 1, R[1] + ((R[2] - R[1]) % n)) if ((q % n) in ls) != (side == 'L'))
                    feat = (g1 % 3, g2 % 3, per[R[0]] % 3, per[R[1]] % 3, per[R[2]] % 3, inside)
                    fs = feats.setdefault(feat, [0, 99, -99])
                    fs[0] += 1; fs[1] = min(fs[1], loss); fs[2] = max(fs[2], loss)
                    if best is None or loss < best:
                        best = loss
                    if loss > 0 and shown < 5:
                        shown += 1
                        print("   loss %d: y=%s left=%s triple=%s (%s) lam=%d d=%d dz=%d" % (
                            loss, arr, sorted(ls), R, side, lam, d, dz))
        per_y_best[best] = per_y_best.get(best, 0) + 1
    print("n=%d, %d elements (rotation times %d transpositions)" % (n, samples, ktr))
    print("   loss over all (lift, consecutive triple): %s" % dict(sorted((k, v) for k, v in hist.items() if isinstance(k, int))))
    print("   other: %s" % {k: v for k, v in hist.items() if not isinstance(k, int)})
    print("   best loss per element: %s" % dict(sorted((k, v) for k, v in per_y_best.items() if k is not None)))
    print("   classes (gap1, gap2, c1, c2, c3 mod 3, crossings inside) with largest loss <= 0:")
    for feat in sorted(feats):
        cnt, lo, hi = feats[feat]
        if hi <= 0:
            print("      %s: count %d, loss from %d to %d" % (feat, cnt, lo, hi))
    print("   classes with equal gaps 0 and equal counts:")
    for feat in sorted(feats):
        if feat[0] == 0 and feat[1] == 0 and feat[2] == feat[3] == feat[4]:
            print("      %s: count %d, loss from %d to %d" % (feat, feats[feat][0], feats[feat][1], feats[feat][2]))


if __name__ == "__main__":
    main()
