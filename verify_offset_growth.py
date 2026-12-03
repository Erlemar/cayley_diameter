"""Verify the unequal-width insertion criterion and construct its rational cone rays."""
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from random import Random

from wrapped4_four_mark import four_mark_word
from wrapped4_monotone_growth import defect, grow_with_quotas
from wrapped4_paired_blocks import replay


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def constraints(gaps, right):
    """Inequalities for the chamber comparing every subset sum to right."""
    m = len(gaps)
    point = (*gaps, right)
    rows = [tuple(int(i == j) for i in range(m+1)) for j in range(m)]
    for subset in product(range(2), repeat=m):
        row = (*subset, -1)
        value = dot(row, point)
        if value >= 0:
            rows.append(row)
        if value <= 0:
            rows.append(tuple(-x for x in row))
    return rows


def null_vector(rows, size):
    """A vector orthogonal to all rows, or None for a trivial kernel."""
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for j, u in sorted(pivots.items()):
            if v[j]:
                v = [a-v[j]*b for a, b in zip(v, u)]
        k = next((i for i, x in enumerate(v) if x), None)
        if k is not None:
            pivots[k] = [x/v[k] for x in v]
    free = next((i for i in range(size) if i not in pivots), None)
    if free is None:
        return None
    v = [Fraction(i == free) for i in range(size)]
    for j, u in sorted(pivots.items(), reverse=True):
        v[j] = -dot(v, u)
    return v


def decompose(gaps, right):
    """Decompose (gaps, right) into integral extreme rays with rational coefficients."""
    if any(g < 0 for g in gaps) or not 0 <= right <= sum(gaps):
        raise ValueError('Expected nonnegative gaps and a feasible right share.')
    m = len(gaps)
    rows = constraints(gaps, right)
    rest = list(map(Fraction, (*gaps, right)))
    result = []
    while any(rest):
        point = rest.copy()
        while True:
            active = [u for u in rows if not dot(u, point)]
            v = null_vector([*active, (1,)*m+(0,)], m+1)
            if v is None:
                break
            step = min(-dot(u, point)/dot(u, v) for u in rows if dot(u, v) < 0)
            point = [x+step*y for x, y in zip(point, v)]
        scale = lcm(*(x.denominator for x in point))
        integers = [int(x*scale) for x in point]
        common = gcd(*integers)
        ray = tuple(x//common for x in integers)
        coefficient = min(dot(u, rest)/dot(u, ray) for u in rows if dot(u, ray) > 0)
        rest = [x-coefficient*y for x, y in zip(rest, ray)]
        result.append((coefficient, ray))
    assert len(result) <= m+1
    return result


def permits_growth(gaps, a, b, packets, right, slack):
    """Test both subset quotas for the two ordinary winding directions."""
    if any(k and g <= slack for g, k in zip(gaps, packets)):
        return False
    left = sum(packets)-right
    for subset in product(range(2), repeat=len(gaps)):
        count = dot(subset, packets)
        fixed = dot(subset, gaps)
        if (count > right and fixed <= a+slack) or (count > left and fixed <= b+slack):
            return False
    return True


def smaller_profile(gaps, a, b, q, charge):
    """Remove a permitted ray, or one triple from a long gap at a bounded width."""
    m = len(gaps)
    if sum(gaps)+m != a+b or q+charge < 0:
        raise ValueError('The widths, gaps and charge must describe a valid budget.')
    slack = q+charge
    base = m+q+2*abs(charge)+12
    if min(a, b) < base:
        k = max(range(m), key=lambda i: gaps[i])
        small = min(a, b)
        if max(a, b)-3 <= abs(charge) or gaps[k]-3 <= 2*small+slack:
            return None
        packets = tuple(int(i == k) for i in range(m))
        return packets, int(b <= a)
    rest = list(gaps)
    reserve = 2*base-m
    for i, g in enumerate(rest):
        used = min(g, reserve)
        rest[i] -= used
        reserve -= used
    for coefficient, ray in sorted(decompose(rest, a-base), reverse=True):
        packets, right = ray[:-1], ray[-1]
        left = sum(packets)-right
        child = [g-3*k for g, k in zip(gaps, packets)]
        x, y = a-3*right, b-3*left
        if min(x, y) >= base and min(child) >= 0 and permits_growth(child, x, y, packets, right, slack):
            return packets, right
        assert coefficient <= base+slack+3
    return None


def verify():
    rng = Random(84723)
    count = 0
    for m in range(2, 7):
        for _ in range(20):
            g = [rng.randrange(2000) for i in range(m)]
            w = rng.randrange(sum(g)+1)
            parts = decompose(g, w)
            assert all(c > 0 and all(dot(row, r) >= 0 for row in constraints(g, w)) for c, r in parts)
            assert [sum(c*r[j] for c, r in parts) for j in range(m+1)] == [*g, w]
            for c, r in parts:
                assert all(v*v <= m**m for v in r)
            count += 1
    replays = 0
    for m in (2, 3, 4):
        for a, b in ((80, 35), (41, 90), (116, 4), (3, 120), (94, 86)):
            n = a+b
            order = list(range(m))
            order = order[1:]+order[:1]
            sites = sorted(rng.sample(range(n), m))
            g = [(j-i-1)%n for i, j in zip(sites, sites[1:]+sites[:1])]
            full = list(range(n))
            for j, k in enumerate(order):
                full[sites[j]] = sites[k]
            q = defect(full)
            result = smaller_profile(g, a, b, q, 4)
            if result is None:
                continue
            packets, right = result
            child_g = [v-3*k for v, k in zip(g, packets)]
            x = a-3*right
            y = b-3*(sum(packets)-right)
            positions = [0]
            for gap in child_g[:-1]:
                positions.append(positions[-1]+gap+1)
            t = list(range(x+y))
            for j, k in enumerate(order):
                t[positions[j]] = positions[k]
            p = [(v+y)%(x+y) for v in t]
            word = four_mark_word(p, y)
            if 3*len(word) > x*y+4:
                continue
            expanded, width, path = grow_with_quotas(t, y, word, packets, right)
            assert width == b and len(expanded) == n
            assert 3*len(path)-a*b == 3*len(word)-x*y
            assert replay([(v+width)%n for v in expanded], path, True) == list(range(n))
            replays += 1
    assert replays >= 6
    print('Verified', count, 'exact rational cone decompositions and', replays, 'unequal-width physical enlargements.')


if __name__ == '__main__':
    verify()
