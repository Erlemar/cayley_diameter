"""Analyse the 'obstructed near-top' dump written by bfs3 (<prefix>_topobs.bin).

Each u64 = rank | depth << 56, for permutations x with deficit Delta = X - L(x) in {0..8, 10} and
waste W = 3d - L >= Wmin + 6.   For each Delta we classify the elements up to the dihedral conjugation
(rotation of the cycle, reflection) and inversion, and print the orbit types as rotation + defect sigma.

usage: analyze_topobs.py n file [max_types_per_delta]
"""
import math
import sys
from collections import defaultdict

import numpy as np

n = int(sys.argv[1])
path = sys.argv[2]
maxtypes = int(sys.argv[3]) if len(sys.argv) > 3 else 12
raw = np.fromfile(path, dtype=np.uint64)
ranks = raw & np.uint64((1 << 56) - 1)
depth = (raw >> np.uint64(56)).astype(np.int64)
N = len(raw)
print(f"n={n} entries={N}")
X = n * n // 4


def unrank_all(r):
    r = r.astype(np.int64).copy()
    arr = np.zeros((len(r), n), dtype=np.int8)
    avail = np.tile(np.arange(n, dtype=np.int8), (len(r), 1))
    for i in range(n):
        f = math.factorial(n - 1 - i)
        d = r // f
        r -= d * f
        arr[:, i] = avail[np.arange(len(r)), d]
        # remove chosen element: shift left the tail
        mask = np.arange(n)[None, :] >= d[:, None]
        shifted = np.concatenate([avail[:, 1:], avail[:, -1:]], axis=1)
        avail = np.where(mask, shifted, avail)
    return arr


def Lmin(arr):
    """vectorised minimal lift length"""
    m = arr.shape[0]
    pos = np.arange(n)[None, :]
    e = (arr.astype(np.int64) - pos) % n
    k = (arr.astype(np.int64) < pos).sum(1)
    order = np.argsort(-e, axis=1, kind="stable")
    rnk = np.empty_like(order)
    rnk[np.arange(m)[:, None], order] = np.arange(n)[None, :]
    d = np.where(rnk < k[:, None], e - n, e)
    t = pos + d
    L = np.zeros(m, dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            L += (t[:, j] < t[:, i]).astype(np.int64) + (t[:, j] - n > t[:, i]).astype(np.int64)
    return L, e, k


CH = 200000
stats = defaultdict(int)
types = defaultdict(lambda: defaultdict(int))
examples = {}


def canon(x):
    """canonical form under rotation conjugation, reflection conjugation and inversion"""
    best = None
    xs = [list(x)]
    inv = [0] * n
    for p, v in enumerate(x):
        inv[v] = p
    xs.append(inv)
    for y in list(xs):
        xs.append([(-y[(-p) % n]) % n for p in range(n)])      # reflection conjugate
    for y in xs:
        for s in range(n):
            z = tuple((y[(p - s) % n] + s) % n for p in range(n))
            if best is None or z < best:
                best = z
    return best


for a0 in range(0, N, CH):
    arr = unrank_all(ranks[a0:a0 + CH])
    L, e, k = Lmin(arr)
    dep = depth[a0:a0 + CH]
    Dl = X - L
    wmin = 2 * (L % 3)
    kk = (3 * dep - L - wmin) // 6
    for i in range(len(arr)):
        key = (int(Dl[i]), int(kk[i]))
        stats[key] += 1
        if Dl[i] <= 6 or stats[key] <= 3000:
            c = canon([int(v) for v in arr[i]])
            types[key][c] += 1
            examples.setdefault((key, c), [int(v) for v in arr[i]])

print("counts by (Delta, k):")
for key in sorted(stats):
    print(f"   Delta={key[0]} k={key[1]}: {stats[key]} elements, {len(types[key])} orbit types (of those classified)")


def cycles(sig):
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


for key in sorted(types):
    if key[0] > 6:
        continue
    print(f"--- Delta={key[0]} k={key[1]}: orbit types (size, canonical x, defect sigma at offsets floor(n/2) and ceil(n/2))")
    for c, cnt in sorted(types[key].items(), key=lambda t: -t[1])[:maxtypes]:
        x = list(c)
        descr = []
        for b in sorted({n // 2, (n + 1) // 2}):
            sig = [(x[i] - b) % n for i in range(n)]
            cyc = cycles(sig)
            moved = sum(len(cy) for cy in cyc)
            descr.append(f"b={b}: r={moved - len(cyc)} cyc={cyc}")
        print(f"   {cnt:6d}  {x}   " + " | ".join(descr))
