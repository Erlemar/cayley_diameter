"""Does every permutation with a run of at least four tokens have a GOOD geodesic?

good (section 14.3): for every run with at least four tokens there are two different bonds, one clean in direction
R and one clean in direction L, with c(R) + c(L) = n.  The script samples permutations of S_n from the exact
distance table, keeps those with a run of four or more tokens, tries several random geodesics and reports how
often a good one is found.            usage: good_word_test.py n samples seed [tries]
"""
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import block_insert_sim as bs
from inflation_e1_verify import runs_of, clean_pairs

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def is_good(arr, word):
    n = len(arr)
    cp = clean_pairs(arr, word)
    runs, cyclic = runs_of(arr)
    why = "good"
    for run in runs:
        if len(run) < 4:
            continue
        inner = run if cyclic else run[:-1]
        Rs = [(t, cp[(t, "R")]) for t in inner if cp.get((t, "R")) is not None]
        Ls = [(t, cp[(t, "L")]) for t in inner if cp.get((t, "L")) is not None]
        ok = False
        clean_both = False
        for tR, cR in Rs:
            for tL, cL in Ls:
                if tR != tL:
                    clean_both = True
                    if cR + cL == n:
                        ok = True
        if not ok:
            why = "no clean pair of bonds" if not clean_both else "clean, but c(R) + c(L) is not n"
            return False, why
    return True, why


def main():
    n, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    tries = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    dist = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    stats = {}
    found = 0
    shown = 0
    while found < samples:
        # plant a run: choose a run length r in 4..6 and a random arrangement of the rest
        r = rng.choice((4, 4, 5, 6))
        items = list(range(n - r + 1))
        rng.shuffle(items)
        # item 0 stands for the run; expand
        arr_items = []
        for it in items:
            if it == 0:
                arr_items.extend(("run", i) for i in range(r))
            else:
                arr_items.append(("tok", it))
        # targets: a random order of the items again
        tgt_items = list(range(n - r + 1))
        rng.shuffle(tgt_items)
        tgt = {}
        v = 0
        for it in tgt_items:
            if it == 0:
                for i in range(r):
                    tgt[("run", i)] = v
                    v += 1
            else:
                tgt[("tok", it)] = v
                v += 1
        arr = [tgt[x] for x in arr_items]
        rot = rng.randrange(n)
        arr = [(arr[(p + rot) % n] + rng.randrange(1) ) % n for p in range(n)]
        found += 1
        res = None
        for _ in range(tries):
            word = bs.geodesic(arr, dist, rng)
            ok, why = is_good(arr, word)
            if ok:
                res = "good"
                break
            res = why
        stats[res] = stats.get(res, 0) + 1
        if res != "good" and shown < 6:
            shown += 1
            L = gg.lmin(arr)
            print("   %s: %s  L=%d d=%d" % (res, arr, L, int(dist[gg.rank_of(arr)])))
    print("n=%d: %s" % (n, stats))


if __name__ == "__main__":
    main()
