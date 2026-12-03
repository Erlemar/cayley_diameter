"""Certified local bridge inequalities and the finite compatible-stage reduction."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb
from random import Random

from wrapped4_bridge import apply_affine, bridges, compatible_word, growth, source_from_code


# (coefficient of old zeros, constant, coefficient of occupied ends)
WEIGHTS = ((2, 3, 1), (3, 6, 1), (4, 8, 2), (5, 11, 3),
           (6, 14, 4), (7, 17, 5), (8, 20, 6), (9, 24, 6), (10, 27, 7))

# (old zeros, number of occupied ends, minimum continuing sites)
SEGMENTS = ((0, 0, 0), (1, 0, 2), (1, 1, 1), (2, 0, 2),
            (2, 1, 2), (2, 2, 1), (3, 0, 10), (3, 1, 6),
            (3, 2, 2), (4, 2, 6))


def template_bank():
    return bridges() + bridges("compatible_stage_bridges.json")


def verify_segments(bank):
    assert len(bank) == 36
    for seed in bank:
        x, a, b, y = seed.gaps
        assert min(x, y) == 0 and max(x, y) <= 2 and max(a, b) <= 5
        assert len(seed.moves) - seed.width + 3 in (0, 2)
    covered = {g for g in product(range(9), repeat=4)
               if any(growth(seed, g) is not None for seed in bank)}
    minima = {(v, b): H for v, b, H in SEGMENTS}
    # A gap between two dropped sites can be empty or contain only high sites.
    tiles = {(0, 1, 1, 0, 1): 0, (0, 0, 0, 0, 0): 1}
    checked = 0
    for v in range(1, 7):
        if v == 6:
            # Take the smallest block containing the six successive zeros.
            layouts = ((0, *g, 0) for g in product(range(9), repeat=5))
        else:
            layouts = product(range(9), repeat=v + 1)
        for g in layouts:
            if v < 6:
                if v == 1 and g == (0, 0):
                    continue
                if v >= 2 and (g[0] == g[1] == 0 or g[-2] == g[-1] == 0):
                    continue
            checked += 1
            if any(g[j:j+4] in covered for j in range(v-2)):
                continue
            b = int(g[0] == 0) + int(g[-1] == 0)
            assert (v, b) in minima and sum(g) >= minima[v, b], (v, g)
            if v >= 2 and any(g[i] == g[i+1] == 0 for i in range(v)):
                continue
            old_pairs = sum(x == 0 for x in g[1:-1])
            key = v, int(g[0] == 0), int(g[-1] == 0), old_pairs, b
            tiles[key] = min(sum(g), tiles.get(key, sum(g)))
    for v, b, H in SEGMENTS:
        assert H >= v - 1
        assert all(H + c*b >= a*v - (V-c) for a, V, c in WEIGHTS)
    assert len(tiles) == 15
    return checked, [(*key, h) for key, h in tiles.items()]


def ceiling(x, y):
    return -(-x // y)


def lower_gain(n, x):
    return max(ceiling(2*x, 7), *(ceiling((a+1)*x-n, V-1) for a, V, _ in WEIGHTS))


def numerical_cases():
    cases = []
    for n in range(20, 567):
        T = n*n // 4
        cap = (T+4) // 3
        for z in range(3, min(28, n-1) + 1):
            x = z
            gains = []
            while 2*x <= n:
                gains.append(lower_gain(n, x))
                x += gains[-1]
                if 3*x > 2*n:
                    break
                r = len(gains)
                height_count = max(2, r)
                min_c = max(comb(height_count, 2), sum(j*d for j, d in enumerate(gains)))
                min_d = max(comb(height_count, 2), sum((r-1-j)*d for j, d in enumerate(gains)))
                for q in range(3, 6*r+1, 3):
                    if 3*(x-z) > 4*q:
                        continue
                    for M in range(3*(height_count+1), min(z+q, n-1)+1, 3):
                        A = M*(n-M)
                        if (M <= z or T-A > 6*r+1-q or A-q+6*(r+1) <= 3*cap
                                or 3*(n-z) > z*(n-M)):
                            continue
                        e = M-z
                        for m in range(max(e+1, x-z, height_count),
                                       min(4*q//3, e+q, n-z-1)+1):
                            if M*(m-e)-q < 3*(m+min_c) or M*e+q < 3*(m+min_d):
                                continue
                            if (n-z-m)*max(3, M-m)+3*m > z*(n-M):
                                continue
                            cases.append((n, z, M, m, q, r))
    return cases


@cache
def possible_cycles(z, M, m, q, t):
    """Partition the charge, total winding and middle sites among bounded cycles."""
    # (charge, winding, middle sites, minimum moved zero sites).
    choices = []
    for h in range(3, q+1, 3):
        for u in range(1, min(h, t)+1):
            entries = M*u-h
            for a in range(max(0, ceiling(entries, M-3)),
                           min(m, entries//3, h+1, z*u//3)+1):
                b = max(0, u+1-a)
                if a+b <= h+1 and 3*a+b <= z*u:
                    choices.append((h, u, a, b))

    def fit(middle, charge, winding, zeros, start, taken):
        if charge == 0:
            return middle == winding == 0
        if (winding < 1 or winding > charge or 3*middle > z*winding
                or middle > charge + min(winding, charge//3)):
            return False
        for i in range(start, len(choices)):
            h, u, a, b = choices[i]
            if h > charge:
                break
            if u > winding or a > middle or b > zeros:
                continue
            left = h-(a+b-1)
            updated = []
            for v, x, y, available in taken:
                cross = int(ceiling(3*a, u) + ceiling(3*x, v) - 6 > z)
                if u == v == 1:
                    cross = max(cross, ceiling(3*(a+x)+b+y-z, 6)-1)
                left -= cross
                if left < 0 or cross > available:
                    break
                updated.append((v, x, y, available-cross))
            else:
                updated.append((u, a, b, left))
                if fit(middle-a, charge-h, winding-u, zeros-b, i, updated):
                    return True
        return False

    return fit(m, q, t, z, 0, [])


def regular_rows(z, M, m, q):
    t = z+m-M
    # Cumulative maximal contribution of regular rows in one source gap.
    cost = [0]
    for j in range(t):
        cost.append(cost[-1] + 3 + 3*min((M-6)//3, j//3))
    for irregular in range(min(m, z*t-3*m)+1):
        regular = m-irregular
        blocks, rest = divmod(regular, t)
        total = M*t-q
        if 3*regular+6*irregular <= total <= (M-3)*irregular+blocks*cost[t]+cost[rest]:
            return True
    return False


def stage_table(tiles, limit):
    """Cheapest circular length for a transition of zero and adjacency counts."""
    table = defaultdict(list)
    current = {(v, p, j, L, R): 1+v+H for v, L, R, p, j, H in tiles}
    for d in range(1, limit+1):
        if not current:
            break
        closed, following = {}, {}
        for (v, p, j, L, R), n in current.items():
            if not (L and R):
                key = v, p, j
                closed[key] = min(n, closed.get(key, limit+1))
            for w, left, right, a, b, high in tiles:
                size = n+1+w+high
                if size > limit or R and left:
                    continue
                key = v+w, p+a, j+b, L, right
                if size < following.get(key, limit+1):
                    following[key] = size
        for (v, p, j), size in closed.items():
            table[v, p].append((d, p+j, size))
        current = following
    return table


def frontier(points):
    best = float("inf")
    result = []
    for a, b in sorted(set(points)):
        if b < best:
            result.append((a, b))
            best = b
    return result


def route_bounds(table):
    @cache
    def routes(n, z, m, r):
        @cache
        def steps(x, pairs, left):
            if left == 0:
                return [(0, 0)]
            options = []
            for gain, new_pairs, size in table[x, pairs]:
                y = x+gain
                if size <= n and y <= z+m and 3*y <= 2*n:
                    for a, b in steps(y, new_pairs, left-1):
                        options.append((a+(r-left)*gain, b+(left-1)*gain))
            return frontier(options)

        return frontier(point for p in range(max(0, 2*z-n), z//2+1)
                        for point in steps(z, p, r))
    return routes


def verify():
    bank = template_bank()
    count, tiles = verify_segments(bank)
    cases = numerical_cases()
    assert len(cases) == 5927 and max(row[0] for row in cases) == 98
    assert max(row[1] for row in cases) == 22
    cycles = [(n,z,M,m,q,r) for n,z,M,m,q,r in cases
              if possible_cycles(z,M,m,q,m+z-M)]
    assert len(cycles) == 2103 and max(x[0] for x in cycles) == 62
    routes = route_bounds(stage_table(tiles, 62))
    left = []
    for n,z,M,m,q,r in cycles:
        if not regular_rows(z,M,m,q):
            continue
        if not any(3*(m+a) <= M*(m+z-M)-q and 3*(m+b) <= M*(M-z)+q
                   for a, b in routes(n,z,m,r)):
            continue
        left.append((n,z,M,m,q,r))
    large = [row for row in left if row[0] > 56]
    assert len(left) == 1274 and len(large) == 9
    for n,z,M,m,q,r in large:
        assert (M,m,q,r) == (30,16,12,2) and z in (18,19)
        forward = 8-(m+z-M)  # four four-cycles, with all windings at least one
        assert forward >= 2 and z < 6*forward+6
    remaining = [row for row in left if row[0] <= 56]
    assert max(x[0] for x in remaining) == 56
    rng = Random(643119)
    for _ in range(100):
        n = rng.randrange(8, 70)
        code = [0] * rng.randint(3, n-1)
        code += [3*rng.randrange(1, 10) for _ in range(n-len(code))]
        rng.shuffle(code)
        word, stages = compatible_word(code, bank)
        assert apply_affine(source_from_code(code), word) == list(range(n))
        assert len(word) == sum(code)//3 + sum(extra for _, extra in stages)
    print(f"Replayed {len(bank)} seeds and 100 full words. Checked {count} "
          f"segment configurations. Case counts: {len(cases)}, {len(cycles)}, "
          f"{len(left)}, {len(remaining)}. Remaining maxima: n=56, z=22.")
    return remaining


if __name__ == "__main__":
    verify()
