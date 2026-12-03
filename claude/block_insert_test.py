"""Block insertion monotonicity test on exact distance tables.

y' in S_m, y in S_(m+3) obtained by inserting three adjacent tokens with adjacent targets (same order).
Compare the wastes W = 3 d - L.  Claim to test: W(y) <= W(y') (block insertion never increases the waste) and
E-accounting.  usage: block_insert_test.py m samples seed
"""
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def insert_block(arr, p, q):
    """arr: permutation of 0..m-1 (arr[pos] = target).  Insert three tokens at positions p, p+1, p+2 (the old
    tokens at positions >= p shift by 3) with targets q, q+1, q+2 (old targets >= q shift by 3)."""
    m = len(arr)
    new = []
    for pos in range(m + 1):
        if pos == p:
            new.extend([q, q + 1, q + 2])
        if pos < m:
            t = arr[pos]
            new.append(t + 3 if t >= q else t)
    return new


def main():
    m, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    n = m + 3
    dm = np.memmap("%s/dist_n%d.bin" % (S, m), dtype=np.uint8, mode="r")
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    stats = {}
    worst = []
    for _ in range(samples):
        arr = list(range(m))
        rng.shuffle(arr)
        p = rng.randrange(m + 1)
        q = rng.randrange(m + 1)
        y = insert_block(arr, p, q)
        L1 = gg.lmin(arr); d1 = int(dm[gg.rank_of(arr)])
        L2 = gg.lmin(y); d2 = int(dn[gg.rank_of(y)])
        W1 = 3 * d1 - L1; W2 = 3 * d2 - L2
        key = W2 - W1
        stats[key] = stats.get(key, 0) + 1
        if key > 0 and len(worst) < 8:
            worst.append((arr, p, q, L1, d1, L2, d2))
    print("m=%d -> n=%d, %d random insertions; distribution of W(y) - W(y'):" % (m, n, samples))
    for k in sorted(stats):
        print("   %+d : %d" % (k, stats[k]))
    for wv in worst:
        print("   increase example: y'=%s p=%d q=%d  L'=%d d'=%d  L=%d d=%d" % wv)


if __name__ == "__main__":
    main()
