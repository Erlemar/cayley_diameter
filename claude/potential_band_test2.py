"""As potential_band_test.py, but with perfect left jumps allowed as well (psi_search.exe, kmode 1) and the
jumps of type (a) restricted by the potential rule (amode 1) or free (amode 0).
usage: potential_band_test2.py n samples seed k amode [cap]"""
import random, subprocess, sys
import numpy as np
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
from potential_band_test import min_lifts, mirror
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/psi_search.exe"
S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"
n, samples, seed, k, amode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
cap = int(sys.argv[6]) if len(sys.argv) > 6 else 30
dist = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r") if n <= 12 else None
rng = random.Random(seed)
X = n * n // 4
delta = (3, 2, 4)[X % 3]
tab = {}; shown = 0
for _ in range(samples):
    K = n // 2
    pi = list(range(n))
    for _k in range(k):
        i, j = rng.sample(range(n), 2)
        pi[i], pi[j] = pi[j], pi[i]
    arr = [(pi[p] + K) % n for p in range(n)]
    L = gg.lmin(arr); E = X - L
    W = 3 * int(dist[gg.rank_of(arr)]) - L if dist is not None else None
    best = None
    for a2 in (arr, mirror(arr)):
        Lm, lifts = min_lifts(a2, cap)
        lines = [",".join(map(str, a2)) + " " + " ".join(map(str, left)) for left in lifts]
        out = subprocess.run([EXE, str(n), "1", amode, "300000", "6"], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
        for ln in out.splitlines():
            if " B=" in ln:
                B = int(ln.split(" B=")[1].split()[0])
                if best is None or 2 * B < best:
                    best = 2 * B
    if best is None:
        key = "no word"
    elif W is not None and best == W:
        key = "waste = true W"
    elif best <= E + delta:
        key = "within E + delta"
    else:
        key = "above E + delta"
    tab.setdefault(E, {}); tab[E][key] = tab[E].get(key, 0) + 1
    if key in ("no word", "above E + delta") and shown < 6:
        shown += 1
        print("   %s: %s E=%d W=%s best=%s" % (key, arr, E, W, best))
print("n=%d k=%d amode=%s: %d samples" % (n, k, amode, samples))
for E in sorted(tab):
    print("   E=%d: %s" % (E, tab[E]))
