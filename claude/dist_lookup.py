"""Exact distance lookup in Cay(S_n, wrapped 4-cycles) from the BFS byte tables (n <= 12).

Convention: arr[pos] = token (= home position of the token sitting at pos); d(arr) = distance to identity.
"""
import math
import os

import numpy as np

SCR = ("C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/"
       "c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad")
_tabs = {}


def table(n):
    if n not in _tabs:
        path = os.path.join(SCR, f"dist_n{n}.bin")
        _tabs[n] = np.memmap(path, dtype=np.uint8, mode="r")
    return _tabs[n]


def rank(arr):
    n = len(arr)
    r = 0
    for i in range(n):
        c = sum(1 for j in range(i + 1, n) if arr[j] < arr[i])
        r += c * math.factorial(n - 1 - i)
    return r


def dist(arr):
    return int(table(len(arr))[rank(arr)])


def f(L):
    return (L + 2 * (L % 3)) // 3


def D(n):
    return ((n * n) // 4 + 4) // 3


def lift_data(arr):
    """Minimal-lift displacement vector, L, and admissible offset interval [blo, bhi]."""
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    k = sum(1 for p in range(n) if arr[p] < p)
    idx = sorted(range(n), key=lambda p: -e[p])
    d = [0] * n
    for t, p in enumerate(idx):
        d[p] = e[p] - n if t < k else e[p]
    bhi = e[idx[k - 1]] if k >= 1 else n
    blo = e[idx[k]] if k < n else 0
    L = 0
    for i in range(n):
        ti = i + d[i]
        for j in range(i + 1, n):
            tj = j + d[j]
            L += (tj < ti) + (tj - n > ti)
    return d, L, blo, bhi


def rot_sigma(n, b, sigma):
    """p = rho_b sigma: p(i) = sigma(i) + b (mod n)."""
    return [(sigma[i] + b) % n for i in range(n)]
