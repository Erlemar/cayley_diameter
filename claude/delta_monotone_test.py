"""Test: Delta(y) = 3 d(y) - K (n - K), K = number of tokens with target < position.
Claim under test: block insertion never increases Delta, i.e. Delta(y) <= Delta(y1) when y is y1 with a block of
three adjacent tokens with adjacent targets inserted.   usage: delta_monotone_test.py m samples seed [near]"""
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
from block_insert_sim import insert_block

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def main():
    m, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    near = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    n = m + 3
    dm = np.memmap("%s/dist_n%d.bin" % (S, m), dtype=np.uint8, mode="r")
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    stats = {}
    shown = 0
    for _ in range(samples):
        if near >= 0:
            b = rng.choice([m // 2, (m + 1) // 2])
            pi = list(range(m))
            for _k in range(near):
                i, j = rng.sample(range(m), 2)
                pi[i], pi[j] = pi[j], pi[i]
            arr = [(pi[x] + b) % m for x in range(m)]
        else:
            arr = list(range(m)); rng.shuffle(arr)
        p = rng.randrange(m + 1); q = rng.randrange(m + 1)
        y = insert_block(arr, p, q)
        K1 = sum(1 for x in range(m) if arr[x] < x)
        K2 = sum(1 for x in range(n) if y[x] < x)
        d1 = int(dm[gg.rank_of(arr)]); d2 = int(dn[gg.rank_of(y)])
        D1 = 3 * d1 - K1 * (m - K1); D2 = 3 * d2 - K2 * (n - K2)
        key = D2 - D1
        stats[key] = stats.get(key, 0) + 1
        if key > 0 and shown < 8:
            shown += 1
            print("   increase: y1=%s p=%d q=%d K1=%d d1=%d  K=%d d=%d  Delta %d -> %d" % (arr, p, q, K1, d1, K2, d2, D1, D2))
    print("m=%d -> n=%d near=%d: distribution of Delta(y) - Delta(y1): %s" % (m, n, near, dict(sorted(stats.items()))))


if __name__ == "__main__":
    main()
