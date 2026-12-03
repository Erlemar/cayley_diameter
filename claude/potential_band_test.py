"""Does every element near the top have a one-direction word obeying the potential rule?

Sample: rotation by K times a product of k random transpositions, K = n // 2 (so 3 | K when n = 12, 18).
For each element: all minimal binary lifts (at most `cap`), and the mirror image (left jumps become right jumps).
jonly.exe (mode 0) looks for a right-jumps-only word under the potential rule; such a word has waste exactly
Psi of the lift.  Reported per element: E, true W (n = 12 only, from the table), the least Psi over the lifts
that admit a word, or "none".

usage: potential_band_test.py n samples seed k [cap]
"""
import itertools
import random
import subprocess
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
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


def min_lifts(arr, cap):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    best = None
    out = []
    for left in itertools.combinations(range(n), K):
        ls = set(left)
        t = [p + e[p] - (n if p in ls else 0) for p in range(n)]
        l = afflen(t, n)
        if best is None or l < best:
            best = l
            out = [left]
        elif l == best and len(out) < cap:
            out.append(left)
    return best, out


def mirror(arr):
    n = len(arr)
    return [n - 1 - arr[n - 1 - p] for p in range(n)]


def main():
    n, samples, seed, k = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    cap = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    dist = None
    if n <= 12:
        dist = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    X = n * n // 4
    tab = {}
    shown = 0
    for _ in range(samples):
        K = n // 2
        pi = list(range(n))
        for _k in range(k):
            i, j = rng.sample(range(n), 2)
            pi[i], pi[j] = pi[j], pi[i]
        arr = [(pi[p] + K) % n for p in range(n)]
        L = gg.lmin(arr)
        E = X - L
        W = 3 * int(dist[gg.rank_of(arr)]) - L if dist is not None else None
        best = None
        for variant, a2 in (("J", arr), ("K", mirror(arr))):
            Lm, lifts = min_lifts(a2, cap)
            lines = [",".join(map(str, a2)) + " " + " ".join(map(str, left)) for left in lifts]
            out = subprocess.run([EXE, str(n), "0", "400000"], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
            for ln in out.splitlines():
                if "FOUND" in ln:
                    psi = int(ln.split("psi=")[1].split()[0])
                    if best is None or psi < best:
                        best = psi
        delta = (3, 2, 4)[X % 3]
        if best is None:
            key = "no word"
        elif W is not None and best == W:
            key = "waste = true W"
        elif best <= E + delta:
            key = "waste within E + delta"
        else:
            key = "waste above E + delta"
        tab.setdefault(E, {})
        tab[E][key] = tab[E].get(key, 0) + 1
        if key in ("no word", "waste above E + delta") and shown < 8:
            shown += 1
            print("   %s: %s  E=%d W=%s best=%s" % (key, arr, E, W, best))
    print("n=%d, rotation times %d transpositions, %d samples" % (n, k, samples))
    for E in sorted(tab):
        print("   E=%d: %s" % (E, tab[E]))


if __name__ == "__main__":
    main()
