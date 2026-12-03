"""Is the number c of tokens that must pass an inserted block independent of where the ring is cut?
Rotate the labelling of the small ring (positions and targets) by r and recompute c for the same physical
insertion.   usage: cut_test.py m samples seed"""
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import block_insert_sim as bs

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def main():
    m, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    dm = np.memmap("%s/dist_n%d.bin" % (S, m), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    tab = {}
    for _ in range(samples):
        arr = list(range(m)); rng.shuffle(arr)
        word = bs.geodesic(arr, dm, rng)
        p = rng.randrange(1, m); q = rng.randrange(1, m)      # interior gaps only: no ambiguity at the cut
        need = bs.needs_of(arr, word, p, q)
        c0 = sum(abs(v) for v in need)
        cs = set()
        for r in range(m):
            arr2 = [0] * m
            for pos in range(m):
                arr2[(pos - r) % m] = (arr[pos] - r) % m
            word2 = [((s - r) % m, k) for s, k in word]
            p2 = (p - r) % m; q2 = (q - r) % m
            for pp in ([p2] if p2 else [0, m]):
                for qq in ([q2] if q2 else [0, m]):
                    need2 = bs.needs_of(arr2, word2, pp, qq)
                    cs.add((r, pp, qq, sum(abs(v) for v in need2)))
        vals = sorted(set(v[3] for v in cs))
        key = tuple(vals)
        tab[len(vals)] = tab.get(len(vals), 0) + 1
        if len(vals) > 1 and tab[len(vals)] <= 3:
            print("   arr=%s p=%d q=%d: c takes the values %s over cuts" % (arr, p, q, vals))
    print("number of distinct c over the cuts -> count:", tab)


main()
