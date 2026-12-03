"""Check the crossing, discrepancy and seam triangulation bounds (623)–(625), (627)."""

from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt
from random import Random

from verify_interval_target_extrema import fast_defect


def potential(upper, lower):
    return sum((earlier_upper > lower[j]) + (earlier_lower > upper[j])
               for j in range(len(upper))
               for earlier_upper, earlier_lower in zip(upper[:j], lower[:j]))


def sweep(p, check_steps):
    n = len(p)
    inverse = [0] * n
    for i, value in enumerate(p):
        inverse[value] = i
    upper, lower = [], []
    same = mixed = through = 0
    for i in range(n):
        if p[i] == i:
            continue
        if check_steps:
            previous = potential(upper, lower)
        up = inverse[i] if inverse[i] < i else None
        down = p[i] if p[i] < i else None
        own = opposite = 0
        for site, starts in ((up, upper), (down, lower)):
            if site is not None:
                rank = starts.index(site)
                own += len(starts)-1-rank
                starts.append(starts.pop(rank))
        if check_steps:
            assert potential(upper, lower) <= previous + 2*own
        if up is not None:
            opposite += sum(x > up for x in (lower if down is None else lower[:-1]))
        if down is not None:
            opposite += sum(x > down for x in (upper if up is None else upper[:-1]))
        if up is not None:
            upper.pop()
        if down is not None:
            lower.pop()
        if p[i] > i:
            upper.append(i)
        if inverse[i] > i:
            lower.append(i)
        single = int((up is None) != (down is None))
        if check_steps:
            assert opposite + potential(upper, lower) <= previous + 2*own + single
        assert len(upper) == len(lower)
        same += own
        mixed += opposite
        through += single
    assert not upper and not lower
    moved = sum(i != v for i, v in enumerate(p))
    assert mixed <= 2*same + through
    assert 2*fast_defect(p) == moved + through + 2*same
    return same+mixed


def crossing_neighbors(p):
    neighbors = [0] * len(p)
    for i, j in combinations(range(len(p)), 2):
        a, b = p[i], p[j]
        if len({i, j, a, b}) < 4:
            continue
        lo, hi = sorted((i, a))
        if (lo < j < hi) != (lo < b < hi):
            neighbors[i] |= 1 << j
            neighbors[j] |= 1 << i
    return neighbors


def direct_crossings(p):
    degrees = [row.bit_count() for row in crossing_neighbors(p)]
    return sum(degrees)//2, degrees


def interval_cuts(p, keep=None):
    """Count the retained arrows with exactly one end in each linear interval."""
    n = len(p)
    if keep is None:
        keep = (1 << n)-1
    # Test undirected separations even when removing arrows breaks conservation.
    out_prefix = [0]
    in_prefix = [0]
    inverse = [0] * n
    for i, v in enumerate(p):
        inverse[v] = i
    for i in range(n):
        out_prefix.append(out_prefix[-1] | ((1 << i) & keep))
        in_prefix.append(in_prefix[-1] | ((1 << inverse[i]) & keep))
    cut = [[0]*(n+1) for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n+1):
            # Arrow identifiers whose source or target lies in [i,j), but not both.
            cut[i][j] = (out_prefix[i] ^ out_prefix[j] ^ in_prefix[i] ^ in_prefix[j]).bit_count()
    return cut


def best_separator(cut):
    """Minimize the largest number of separated ends over three balanced parts."""
    n = len(cut)
    optimum = n
    h = n//2
    for a in range(n):
        for b in range(a+1, min(a+h, n-2)+1):
            for c in range(max(b+1, a+n-h), min(n-1, b+h)+1):
                optimum = min(optimum, max(cut[a][b], cut[b][c], cut[a][c]))
    return optimum


def best_triangulation(cut):
    """Minimize the largest cut on all sides and diagonals of a seam triangulation."""
    n = len(cut)
    best = [[0]*n for _ in range(n)]
    for i in range(n-1):
        best[i][i+1] = cut[i][i+1]
    for span in range(2, n):
        for i in range(n-span):
            j = i+span
            split = min(max(best[i][k], best[k][j]) for k in range(i+1, j))
            best[i][j] = max(cut[i][j], split)
    return best[0][-1]


def crossing_deletions(neighbors):
    """After each maximum-degree deletion, return its cost and the remaining crossing degree."""
    keep = (1 << len(neighbors))-1
    for removed in range(len(neighbors)):
        degree, vertex = max(((row & keep).bit_count(), i)
                             for i, row in enumerate(neighbors) if keep & (1 << i))
        yield removed, degree, keep
        if degree == 0:
            break
        keep ^= 1 << vertex


def leakage_limit(crossings):
    height = (isqrt(8*crossings+1)-1)//2
    return 1+height//2


def check(p, all_thresholds=False):
    n = len(p)
    count, degree = direct_crossings(p)
    assert sweep(p, n <= 24) == count
    assert count <= 3*fast_defect(p)
    full = interval_cuts(p)
    optimum = best_separator(full)
    tree = best_triangulation(full)
    assert optimum <= tree <= 2*(isqrt(2*count)+2)
    assert optimum % 2 == 0 and optimum//2 <= isqrt(2*count)+2
    steps = list(crossing_deletions(crossing_neighbors(p)))
    height = min(i + d for i, d, _ in steps)
    assert sum(d for _, d, _ in steps) == count
    assert height*(height+1)//2 <= count
    assert tree % 2 == 0 and tree//2 <= 1+height//2 <= leakage_limit(count)
    if all_thresholds:
        for i, d, keep in steps:
            assert best_triangulation(interval_cuts(p, keep)) <= d+2
            assert tree <= i+d+2
        for s in range(max(degree)+1):
            keep = sum(1 << i for i, d in enumerate(degree) if d <= s)
            dropped = n-keep.bit_count()
            assert dropped*(s+1) <= 2*count
            # A point reaches a seam in floor(s/2)+1 crossings. A mesh edge costs at most two.
            retained = interval_cuts(p, keep)
            assert best_triangulation(retained) <= 2*(s//2+1)+2
            assert tree <= 2*(s//2+1)+2+dropped
    return optimum//2


def fixed_half(n, cache):
    h, e = n//2, n % 2
    for p in cache:
        vals = [cache[tuple((v-b) % n for v in p)] for b in range(n)]
        delta = h*(n-h) - max(b*(n-b)-q for b, (_, q) in enumerate(vals))
        x = max(0, vals[h][0]-n*(1+e))  # n times the positive part in (623)
        if 6*x <= n*n:
            assert x*x <= n*n*delta
        else:
            assert 12*x-n*n <= 36*delta


def prefix_discrepancy_times_n(p):
    """Compute the interval discrepancy over all prefixes at source seam zero."""
    n = len(p)
    selected = [False] * n
    best = 0
    for u, target in enumerate(p, 1):
        selected[target] = True
        error = high = low = 0
        for marked in selected:
            error += n*marked-u
            high = max(high, error)
            low = min(low, error)
        best = max(best, high-low)
    return best


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    boards = 0
    for n in range(3, 9):
        cache = {}
        for p in permutations(range(n)):
            check(p, n <= 6)
            cache[p] = (direct_crossings(p)[0], fast_defect(p))
        fixed_half(n, cache)
        boards += len(cache)
    rng = Random(624)
    larger = 0
    for n in (12, 21, 33, 60):
        for _ in range(10):
            p = list(range(n))
            rng.shuffle(p)
            check(p, n <= 21)
            larger += 1
    for r in (2, 3, 5, 9, 20, 40):
        p = [((i//r+1) % 3)*r+r-1-i%r for i in range(3*r)]
        assert 2*sweep(p, False) == 3*r*(r-1) and 2*fast_defect(p) == r*(r+3)
    for r in range(2, 9):
        n = 2*r*r
        p = [(i+n//2) % n if i % r == 0 else i for i in range(n)]
        assert fast_defect(p) == r*r and check(p) >= 2*r//3
    for n in (*range(4, 82, 2), 96, 120, 192, 256, 288, 512):
        p = [i if i % 2 == 0 else -i % n for i in range(n)]
        half_turned = [(v+n//2) % n for v in p]
        exact = 2*((n+2)**2//16)
        assert prefix_discrepancy_times_n(p) == exact
        assert prefix_discrepancy_times_n(half_turned) == exact
        assert direct_crossings(p)[0] == 0 and fast_defect(p) == n//4
        if n % 24 == 0:
            for start in range(0, n, 12):
                assert sorted(p[start+1:start+12:2]) == list(range(n-11-start, n-start, 2))
            assert (n*n//4-fast_defect(p))//3 == n*(n-1)//12
    print('Exhaustive permutations', boards, 'larger random boards', larger,
          'sharp crossing examples', 6, 'square-root separator examples', 7)
    print('Sharp discrepancy examples', 45, 'including exact-distance half-turns at multiples of 24')
    for n in (10**3, 10**6, 10**9, 10**12):
        T = n*n//4
        B = (n*n+15)//12
        H = min(Fraction(16*n+204, 9), Fraction(67*n+1046+13*(n%2), 45))
        q = (T+H-3*(B+1)).__floor__()
        threshold = (n+7)//8-isqrt(6*q)-3
        print('Sites', n, 'largest certified integer discrepancy from (624)', threshold)
        threshold = (n+7)//8-leakage_limit(3*q)-1
        print('Sites', n, 'largest certified integer discrepancy from (627)', threshold)


if __name__ == '__main__':
    main()
