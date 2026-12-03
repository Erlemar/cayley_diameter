"""Independent rational certificate using only the local gap inequality (545)."""
from fractions import Fraction as Q
from itertools import permutations
from math import isqrt


def chart(p, selected):
    bands = [sorted((p[i], i) for i in selected),
             [(i, p[i]) for i in range(len(p)) if i not in selected]]
    return sum(a[1] > b[1] for band in bands for a, b in zip(band, band[1:]))


def diagonal_type(p):
    n = len(p)
    inverse = [0] * n
    for i, j in enumerate(p):
        inverse[j] = i
    sites = [i for i in range(n) if p[i] != i]
    types = ['O' if i < min(p[i], inverse[i]) else 'C' if i > max(p[i], inverse[i]) else 'S'
             for i in sites]
    cross = 0
    for h, i in enumerate(sites):
        for j in sites[h + 1:]:
            if p[i] > i and p[j] > j:
                cross += i < j < p[i] < p[j]
            elif p[i] < i and p[j] < j:
                cross += p[i] < p[j] < i < j
    u = types.count('S') + 2 * cross
    empty = fixed_edges = bad = isolated = 0
    ears = [0, 0, 0]
    for k, a in enumerate(sites):
        t = (k + 1) % len(sites)
        b = sites[t]
        gap = (b - a - 1) % n
        empty += gap == 0
        fixed_edges += max(0, gap - 1)
        bad += gap > 0 and gap % 3 != 1 and types[k] == types[t] and types[k] != 'S'
        if a >= b or types[k] != 'O' or types[t] != 'C' or p[a] != b or p[b] != a:
            continue
        if gap == 0:
            exposed = int(a > 0 and p[a - 1] == a - 1) + int(b + 1 < n and p[b + 1] == b + 1)
            ears[exposed] += 1
        isolated += gap == 1
    return len(sites), types.count('S'), u, empty, tuple(ears), fixed_edges - bad, isolated


def check_diagrams():
    cases = 0
    for n in range(2, 9):
        for p in permutations(range(n)):
            m, h, u, empty, (e0, e1, e2), y, isolated = diagonal_type(p)
            positive = {i for i, v in enumerate(p) if i < v}
            fixed = [i for i, v in enumerate(p) if i == v]
            for bits in range(1 << len(fixed)):
                selected = positive | {i for j, i in enumerate(fixed) if bits >> j & 1}
                d = chart(p, selected)
                assert 2 * (m - d - u - empty) <= 1 + 2 * h + e1 + 2 * (e2 + y + isolated)
                assert 4 * e0 + 3 * e1 + 2 * e2 <= 2 * empty + 1
                cases += 1
    return cases


def check_auxiliary_counterexample(t):
    n = 15 * t
    p = list(range(n))
    for i in range(0, 3 * t, 3):
        p[i:i + 3] = [i + 1, i + 2, i]
    ends = list(range(3 * t, n, 2))
    for i, j in zip(ends, reversed(ends)):
        p[i] = j
    fixed = [i for i in range(n) if p[i] == i]
    for seam in [0, *fixed]:
        rotated = [(p[(i + seam) % n] - seam) % n for i in range(n)]
        positive = {i for i, v in enumerate(rotated) if i < v}
        available = [i for i, v in enumerate(rotated) if i == v]
        selected = positive | set(available[:n // 2 - len(positive)])
        m, h, u, _, ears, y, a = diagonal_type(rotated)
        d = chart(rotated, selected)
        assert len(selected) == n // 2
        assert (m, h, u, ears, y) == (9*t, t, t, (0, 0, 0), 0)
        if seam == 0:
            assert (d, a) == (6*t-1, 1)
        assert m-d-(2*u+2*sum(ears)+y+a) == t


def upper_sqrt(q):
    den = q.denominator * 10**9
    sq = q.numerator * q.denominator * 10**18
    r = isqrt(sq)
    return Q(r + (r*r < sq), den)


def certify(improvement):
    delta = 3 * improvement
    assert 0 < delta < Q(1, 15)
    threshold = Q(1, 3) - 2 * delta

    def exclude(m0, m1, x0, x1, depth):
        flo, fhi = 1 - m1, 1 - m0
        assert flo > 0
        b = max(Q(0), 2 - 4*m1, 2*m0 - 1)
        u = upper_sqrt(3*fhi*x1)
        remaining = delta - x0
        for _ in range(4):
            coeff = min(b, max(Q(0), 2*flo - 3*u))
            if coeff:
                u = min(u, (upper_sqrt(12*fhi*x1 + coeff**2/4) - coeff/2)/2)
            if u >= flo:
                break
            lam = 1 - u/flo
            # threshold <= h + 6*remaining/lam + Y/2, and h <= u.
            y = max(Q(0), 2*(threshold - u - 6*remaining/lam))
            if y > 12*remaining/lam:
                return 1
            b = max(b, 2*y, 3*y + 2*m0 - 1)
        if depth == 9:
            raise AssertionError(f'Unexcluded box: {m0, m1, x0, x1}')
        mm, xx = (m0+m1)/2, (x0+x1)/2
        return sum(exclude(l, r, a, b, depth+1) for l, r in ((m0, mm), (mm, m1))
                   for a, b in ((x0, xx), (xx, x1)))

    width = (1-2*threshold)/16
    return sum(exclude(threshold+i*width, threshold+(i+1)*width,
                       delta*j/16, delta*(j+1)/16, 0) for i in range(16) for j in range(16))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print(f'Checked the gap inequalities on {check_diagrams():,} colored charts.')
    for t in (4, 10, 30):
        check_auxiliary_counterexample(t)
    for denominator, expected in ((128, 361), (127, 532)):
        leaves = certify(Q(1, denominator))
        assert leaves == expected
        print(f'Unrestricted coefficient {Q(2,9)-Q(1,denominator)} verified in {leaves} rational boxes.')
