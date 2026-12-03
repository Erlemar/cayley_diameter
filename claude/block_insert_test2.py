"""Block insertion test, lift-aware version.

y' in S_m with a minimal binary lift w''; insert three adjacent tokens with adjacent targets and a common
displacement (two choices); the inserted lift w has length L(w'') + 3c, c = number of tokens crossing the block.
Insertion lemma (to be tested): d(y) <= d(y') + c for the best minimal lift / direction, unless the block is
sandwiched by an anti-crossing pair.   usage: block_insert_test2.py m samples seed [near_top]
"""
import itertools
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def afflen(t, n):
    l = 0
    for i in range(n):
        for j in range(i + 1, n):
            D = t[i] - t[j]
            if D > 0:
                l += (D - 1) // n + 1
            elif D < 0:
                l += (-D - 1) // n
    return l


def min_lifts(arr):
    """all binary lifts of minimal length: list of target vectors t (lifted targets)"""
    m = len(arr)
    e = [(arr[p] - p) % m for p in range(m)]
    K = sum(1 for p in range(m) if arr[p] < p)
    best = None
    out = []
    for left in itertools.combinations(range(m), K):
        ls = set(left)
        t = [p + e[p] - (m if p in ls else 0) for p in range(m)]
        l = afflen(t, m)
        if best is None or l < best:
            best = l
            out = [t]
        elif l == best:
            out.append(t)
    return best, out


def main():
    m, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    near = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    n = m + 3
    dm = np.memmap("%s/dist_n%d.bin" % (S, m), dtype=np.uint8, mode="r")
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    stats = {}
    stats_min = {}
    mstats = {}
    shown = 0
    X = m * m // 4
    done = 0
    while done < samples:
        arr = list(range(m))
        rng.shuffle(arr)
        if near >= 0:
            # near-top element: rotation composed with a few random transpositions
            b = m // 2
            pi = list(range(m))
            for _ in range(near):
                i, j = rng.sample(range(m), 2)
                pi[i], pi[j] = pi[j], pi[i]
            arr = [(pi[p] + b) % m for p in range(m)]
        L1, lifts = min_lifts(arr)
        d1 = int(dm[gg.rank_of(arr)])
        p = rng.randrange(m + 1)
        q = rng.randrange(m + 1)
        # big permutation
        y = []
        for pos in range(m + 1):
            if pos == p:
                y.extend([q, q + 1, q + 2])
            if pos < m:
                tv = arr[pos]
                y.append(tv + 3 if tv >= q else tv)
        d2 = int(dn[gg.rank_of(y)])
        L2 = gg.lmin(y)
        # inserted lifts: lifted targets of the old tokens in the big ring
        cbest = None
        for t in lifts:
            # old token at old position pos (new position pos + 3*(pos >= p)); old lifted target t[pos] = tv + m*k
            big = []
            for pos in range(m + 1):
                if pos == p:
                    big.extend([None, None, None])
                if pos < m:
                    k, tv = divmod(t[pos], m)
                    big.append((tv + 3 if tv >= q else tv) + n * k)
            for shift in (0,):
                for i in range(3):
                    big[p + i] = q + i + n * shift
                l = afflen(big, n)
                c3 = l - L1
                if c3 % 3 == 0 and (cbest is None or c3 // 3 < cbest):
                    cbest = c3 // 3
        key = d2 - (d1 + cbest)
        minimal = (L1 + 3 * cbest == L2)
        mstats[minimal] = mstats.get(minimal, 0) + 1
        if minimal:
            stats_min[key] = stats_min.get(key, 0) + 1
        stats[key] = stats.get(key, 0) + 1
        if key > 0 and shown < 6:
            shown += 1
            print("   violation: y'=%s p=%d q=%d d'=%d L'=%d c=%d d=%d L=%d" % (arr, p, q, d1, L1, cbest, d2, L2))
        done += 1
    print("m=%d -> n=%d near=%d: distribution of d(y) - (d(y') + c):" % (m, n, near))
    for k in sorted(stats):
        print("   %+d : %d   (inserted lift minimal: %d)" % (k, stats[k], stats_min.get(k, 0)))
    print("   inserted lift minimal for y:", mstats)


if __name__ == "__main__":
    main()
