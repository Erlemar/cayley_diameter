"""Independent check of the Codex RESIDUE_CAPACITY theorem against exhaustive BFS (n <= 12).

Theorem (as stated in codex/RESIDUE_CAPACITY.md): p = rho_b sigma, 3 | b, sigma with m >= 2 marked points,
ordinal derangement tau and background gaps g.  If some phase choice satisfies  lambda_i <= g_i  for all i
and  0 <= K <= sum C_i  (and, when K = 0, a packet test), then  d_4(p) = (ab - q)/3.

We implement the criterion from the text (only the K >= 1 branch, which needs no packet test) with our own
code, build p, and compare with the BFS distance and with our own minimal length L(p).
"""
import itertools
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
from dist_lookup import dist, lift_data


def affine_code(u, m):
    """outgoing code of the period-m affine sequence u (u[j+m] = u[j]+m)"""
    e = []
    for i in range(m):
        c = 0
        for j in range(i + 1, i + 6 * m):
            uj = u[j % m] + m * (j // m)
            if uj < u[i]:
                c += 1
        e.append(c)
    return e


def cycles_of(tau):
    m = len(tau)
    seen = [False] * m
    out = []
    for i in range(m):
        if not seen[i]:
            c = []
            j = i
            while not seen[j]:
                seen[j] = True
                c.append(j)
                j = tau[j]
            out.append(c)
    return out


def criterion(tau, gaps, b):
    """returns (status, q) with status in {'K>=1', 'K=0', 'infeasible', 'charge', 'quota'}"""
    m = len(tau)
    A = sum(1 for i in range(m) if tau[i] > i)
    D = m - A
    v = b - A
    if not (0 <= v <= sum(gaps)):
        return "quota", None
    u = [tau[i] + A - m * (1 if tau[i] > i else 0) for i in range(m)]
    if sum(u[i] - i for i in range(m)) != 0:
        raise RuntimeError("marked lift not degree zero")
    e = affine_code(u, m)
    q = A * D - sum(e)
    h = [e[i] + v * (1 if tau[i] < i else 0) for i in range(m)]
    cyc = cycles_of(tau)
    # base solutions per cycle: z_{tau(i)} = z_i - h_i (mod 3); consistency <=> closing up
    base = [None] * m
    for c in cyc:
        z = 0
        i = c[0]
        base[i] = 0
        while True:
            j = tau[i]
            z = (z - h[i]) % 3
            if j == c[0]:
                if z != 0:
                    return "charge", q
                break
            base[j] = z
            i = j
    cyc0 = next(k for k, c in enumerate(cyc) if 0 in c)
    best = "infeasible"
    for phases in itertools.product(range(3), repeat=len(cyc)):
        if phases[cyc0] != (-base[0]) % 3:
            continue
        z = [0] * m
        for k, c in enumerate(cyc):
            for i in c:
                z[i] = (base[i] + phases[k]) % 3
        assert z[0] == 0
        lam = [(z[i + 1] - z[i]) % 3 for i in range(m - 1)] + [(v - z[m - 1]) % 3]
        t = sum(lam)
        if (v - t) % 3 != 0:
            continue
        K = (v - t) // 3
        if any(lam[i] > gaps[i] for i in range(m)):
            continue
        C = [(gaps[i] - lam[i]) // 3 for i in range(m)]
        if 0 <= K <= sum(C):
            if K >= 1:
                return "K>=1", q
            best = "K=0"
    return best, q


def build(tau, gaps, b):
    m = len(tau)
    n = m + sum(gaps)
    xs = [0]
    for g in gaps[:-1]:
        xs.append(xs[-1] + g + 1)
    sigma = list(range(n))
    for i in range(m):
        sigma[xs[i]] = xs[tau[i]]
    return [(sigma[c] + b) % n for c in range(n)]


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


stats = {}
mism = []
lenmism = []
for n in range(9, 13):
    for m in range(2, 6):
        for tau in itertools.permutations(range(m)):
            if any(tau[i] == i for i in range(m)):
                continue
            for gaps in compositions(n - m, m):
                for b in range(3, n, 3):
                    a = n - b
                    status, q = criterion(tau, gaps, b)
                    key = (n, status)
                    stats[key] = stats.get(key, 0) + 1
                    if status in ("K>=1", "K=0"):
                        p = build(tau, gaps, b)
                        _, L, blo, bhi = lift_data(p)
                        if L != a * b - q:
                            lenmism.append((n, tau, gaps, b, L, a * b - q))
                    if status == "K>=1":
                        dd = dist(p)
                        if 3 * dd != a * b - q:
                            mism.append((n, tau, gaps, b, dd, (a * b - q) / 3))
for key in sorted(stats):
    print(key, stats[key])
print("length mismatches (L != ab - q) among feasible cases:", len(lenmism), lenmism[:5])
print("distance mismatches among K>=1 cases:", len(mism), mism[:10])
