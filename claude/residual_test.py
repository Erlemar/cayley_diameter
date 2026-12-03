"""Sweep-then-endgame test for lifts without same-type crossings.

A ring: right-movers (particles) with holes h_i, left-movers (sites).  Target arrangement u: the cyclic word of
types in target order; particle i ends after T_i sites.  A residual vector r (r_i = number of sites particle i
still has to pass, r_i = code_i mod 3 plus a multiple of 3, order of particles kept) defines the residual
permutation rho_r: the sorted arrangement with every particle moved back over its last r_i sites.

By the sweep lemma, if the start arrangement has three adjacent left-movers and 3 | b, then
        W(x) <= W(rho_r)       for every admissible r,
because x's lift relative to rho_r has all codes divisible by 3.  This script computes min_r W(rho_r) with the
exact monotone search (mono_one.exe) and compares it with the deficit e = sum h_i.

usage: residual_test.py n samples seed [maxe] [rmax]
"""
import itertools
import random
import subprocess
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/mono_one.exe"


def target_word(word, pi, n, b):
    """types in target order: the token starting at p ends at (pi[p] + b) mod n"""
    u = [None] * n
    for p in range(n):
        u[(pi[p] + b) % n] = word[p]
    return u


def residual_perm(u, r):
    """u: cyclic list of types in target order; r: list of residuals for the particles in the order in which they
    appear in u.  Returns the permutation arr (arr[position] = target) of the residual arrangement, or None if
    the particles would have to pass each other."""
    n = len(u)
    b = sum(1 for c in u if c == "L")
    # site coordinates
    T = []
    cnt = 0
    site_target = []
    part_target = []
    for v in range(n):
        if u[v] == "L":
            site_target.append(v)
            cnt += 1
        else:
            T.append(cnt)
            part_target.append(v)
    a = len(T)
    coord = [T[i] - r[i] for i in range(a)]
    for i in range(a):
        j = (i + 1) % a
        cj = coord[j] + (b if j == 0 else 0)
        if cj < coord[i]:
            return None
    # cyclic sequence: before site s (s = 0..b-1) come the particles with coord = s (mod b), in natural order
    buckets = [[] for _ in range(b)]
    for i in range(a):
        buckets[coord[i] % b].append((coord[i] // b, i))
    seq = []
    for s in range(b):
        # particles whose lifted coordinate is s + k*b: those with smaller k come from later periods; natural order
        for _k, i in sorted(buckets[s], key=lambda t: (-t[0], t[1])):
            seq.append(("R", i))
        seq.append(("L", s))
    tg = [(part_target[i] if kind == "R" else site_target[i]) for kind, i in seq]
    # choose the rotation of positions that makes the arrangement closest to the identity
    best = None
    for rot in range(n):
        arr = [tg[(p + rot) % n] for p in range(n)]
        L = gg.lmin(arr)
        if best is None or L < best[0]:
            best = (L, arr)
    return best


def cost(arr, n, cap):
    L = gg.lmin(arr)
    if L == 0:
        return 0
    f = (L + 2 * (L % 3)) // 3
    T = f
    while 3 * T - L <= cap:
        out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), "300000", "3"], capture_output=True, text=True).stdout
        if "FOUND" in out:
            return 3 * T - L
        T += 2
    return None


def main():
    n, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    maxe = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    rmax = int(sys.argv[5]) if len(sys.argv) > 5 else 5
    a = b = n // 2
    gg.N, gg.A, gg.B = n, a, b
    rng = random.Random(seed)
    done = 0
    tab = {}
    while done < samples:
        pos = sorted(rng.sample(range(n - 1), b))
        word = "".join("L" if p in pos else "R" for p in range(n - 1)) + "R"
        h = [rng.choice((0, 1, 1, 2)) for _ in range(a)]
        e = sum(h)
        if e % 2 or e == 0 or e > maxe:
            continue
        res = gg.build(word, h)
        if res is None:
            continue
        arr, pi = res
        if gg.lmin(arr) != a * b - e:
            continue
        u = target_word(word, pi, n, b)
        # the particles in target order are the same particles in the same cyclic order; find the rotation
        rstart = [p for p in range(n) if word[p] == "R"]
        order_in_u = sorted(range(a), key=lambda i: (pi[rstart[i]] + b) % n)
        codes = [(b - h[i]) % 3 for i in order_in_u]
        best = None
        choices = [[c + 3 * k for k in range(0, (rmax - c) // 3 + 1)] for c in codes]
        for r in itertools.product(*choices):
            if sum(r) > 3 * e:
                continue
            rp = residual_perm(u, list(r))
            if rp is None:
                continue
            Lr, rarr = rp
            if Lr != sum(r):
                continue
            w = cost(rarr, n, e if best is None else min(e, best - 2))
            if w is not None and (best is None or w < best):
                best = w
                if best == 0:
                    break
        done += 1
        key = "endgame <= e" if (best is not None and best <= e) else "endgame > e"
        tab[key] = tab.get(key, 0) + 1
        if best is None or best > e:
            print("   over: %s h=%s e=%d best=%s" % (word, h, e, best), flush=True)
    print("n=%d: %s" % (n, tab))


if __name__ == "__main__":
    main()
