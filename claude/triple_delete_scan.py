"""Which triples of tokens can be deleted from y without loss?

For y in S_n (n = 12 by default) and every set R of three tokens and every cut of the ring, delete the positions
and the targets of R, close up, and get z in S_(n-3).  With Lam = L(y) - L(z), the deletion is called
   exact   if Lam = 0 mod 3 and d(y) <= d(z) + Lam / 3      (the three tokens cost no waste),
and the script reports, for each y, the exact deletions grouped by the shape of R (positions and targets relative
to each other).   usage: triple_delete_scan.py name [name ...]
   names: alt (all adjacent pairs swapped), s102 (pattern 1,0,2), stair (evens +2, odds -2), or a permutation
   written as comma separated targets.
"""
import itertools
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def rotate(arr, r):
    n = len(arr)
    out = [0] * n
    for pos in range(n):
        out[(pos - r) % n] = (arr[pos] - r) % n
    return out


def delete(arr, pos_set):
    """delete the tokens at the given positions (and their targets), close up with the cut at 0"""
    tg = sorted(arr[p] for p in pos_set)
    out = []
    for p in range(len(arr)):
        if p in pos_set:
            continue
        t = arr[p]
        out.append(t - sum(1 for x in tg if x < t))
    return out


def make(name, n):
    b = n // 2
    if name == "alt":
        pi = [p ^ 1 for p in range(n)]
    elif name == "s102":
        pat = [1, 0, 2]
        pi = [pat[p % 3] + (p // 3) * 3 for p in range(n)]
    elif name == "stair":
        pi = [(p + 2) % n if p % 2 == 0 else (p - 2) % n for p in range(n)]
    else:
        return [int(v) for v in name.split(",")]
    return [(pi[p] + b) % n for p in range(n)]


def main():
    n = 12
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    dm = np.memmap("%s/dist_n%d.bin" % (S, n - 3), dtype=np.uint8, mode="r")
    for name in sys.argv[1:]:
        arr = make(name, n)
        L = gg.lmin(arr)
        d = int(dn[gg.rank_of(arr)])
        X = n * n // 4
        print("y = %s : %s   L=%d E=%d d=%d W=%d" % (name, arr, L, X - L, d, 3 * d - L))
        shapes = {}
        best = None
        for r in range(n):
            a2 = rotate(arr, r)
            for R in itertools.combinations(range(n), 3):
                z = delete(a2, set(R))
                Lz = gg.lmin(z)
                dz = int(dm[gg.rank_of(z)])
                lam = L - Lz
                loss = 3 * (d - dz) - lam           # W(y) - W(z)
                if best is None or loss < best:
                    best = loss
                if lam % 3 == 0 and d <= dz + lam // 3:
                    # shape: gaps between the three positions and order of the three targets
                    ps = [(R[1] - R[0]), (R[2] - R[1])]
                    ts = [a2[p] for p in R]
                    order = tuple(sorted(range(3), key=lambda i: ts[i]))
                    tgaps = tuple(sorted(ts))
                    tg = (tgaps[1] - tgaps[0], tgaps[2] - tgaps[1])
                    key = (tuple(ps), order, tg, lam // 3)
                    shapes[key] = shapes.get(key, 0) + 1
        print("   least value of W(y) - W(z) over all deletions: %d" % best)
        print("   exact deletions: %d shapes; (position gaps), target order, (target gaps), cost : count" % len(shapes))
        for key in sorted(shapes, key=lambda k: (k[0], k[2]))[:40]:
            print("      %s %s %s cost %d : %d" % (key[0], key[1], key[2], key[3], shapes[key]))


if __name__ == "__main__":
    main()
