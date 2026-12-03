"""Decode example permutations from a bfs2/bfs3 histogram file and show their rotation+defect structure.

usage: show_examples.py hist.txt n b e [k]
"""
import math
import sys


def unrank(r, n):
    avail = list(range(n))
    arr = []
    for i in range(n):
        f = math.factorial(n - 1 - i)
        d = r // f
        r -= d * f
        arr.append(avail.pop(d))
    return arr


def cycles(sig):
    n = len(sig)
    seen = [False] * n
    out = []
    for i in range(n):
        if not seen[i] and sig[i] != i:
            c = []
            j = i
            while not seen[j]:
                seen[j] = True
                c.append(j)
                j = sig[j]
            out.append(tuple(c))
    return out


path, n, b, e = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ksel = int(sys.argv[5]) if len(sys.argv) > 5 else None
a = n - b
for line in open(path, encoding="utf-8"):
    if line.startswith("#"):
        continue
    p = list(map(int, line.split()))
    bb, ee, d, c = p[:4]
    if bb != b or ee != e:
        continue
    L = a * b - e
    wmin = 2 * (L % 3)
    k = (3 * d - L - wmin) // 6
    if ksel is not None and k != ksel:
        continue
    for r in p[4:]:
        arr = unrank(r, n)
        sig = [(arr[i] - b) % n for i in range(n)]
        cyc = cycles(sig)
        print(f"b={b} e={e} d={d} k={k} count={c}  x={arr}  sigma cycles={cyc}")
