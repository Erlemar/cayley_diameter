"""Exact checks for the unrestricted two-ninths bound from sliding intervals.

Run with Python 3 in the project root. No distance file is required.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import isqrt
from random import Random

from verify_guarded_charts import chart_depths, defect, recut


@lru_cache(maxsize=None)
def triangular_root(z):
    return (1 + isqrt(1 + 8*z)) // 2


@lru_cache(maxsize=None)
def positive_allowance(z, budget):
    """The bin width before charging the negative-through sites."""
    # For a >= ceil(sqrt(z)), t + floor(z/t) is nondecreasing for t >= a.
    return 2*budget + min(
        max(a + z//a, a + budget + z//(a + budget))
        for a in range(1, isqrt(z) + 3)
    )


def bin_width(pos, neg, budget):
    return min(
        positive_allowance(pos, budget) + triangular_root(neg),
        positive_allowance(neg, budget) + triangular_root(pos),
    )


def widths(budget, limit):
    pos = [positive_allowance(z, budget) for z in range(limit+1)]
    neg = [triangular_root(z) for z in range(limit+1)]
    return [
        max(min(pos[t]+neg[z-t], pos[z-t]+neg[t]) for t in range(z//2+1))
        for z in range(limit+1)
    ]


def strict_crossings(p):
    edges = [[], []]
    for i, v in enumerate(p):
        if i != v:
            edges[int(i > v)].append(tuple(sorted((i, v))))
    return tuple(sum(a < c < b < d or c < a < d < b
                     for j, (a, b) in enumerate(group) for c, d in group[j+1:])
                 for group in edges)


def shortest_window(p, count):
    """Minimize the last endpoint over every possible first endpoint."""
    best = len(p)+1
    chosen = None
    edges = [(min(i, v), max(i, v), i) for i, v in enumerate(p)]
    for left in range(len(p)-count+1):
        inside = sorted((end, i) for start, end, i in edges if start >= left)
        if len(inside) < count:
            continue
        width = inside[count-1][0] + 1 - left
        if width < best:
            best = width
            chosen = (left, [i-left for _, i in inside[:count]])
    return best, chosen


def check_placements(order, rng):
    n = len(order)
    pos, neg = strict_crossings(order)
    moved = sum(i != v for i, v in enumerate(order))
    q = defect(order)
    z = q - (moved+1)//2
    assert pos+neg <= z
    largest = 0
    for g in (1, 2):
        span, (cut, arrows) = shortest_window(order, 2*g)
        assert span <= min(n, 2*bin_width(pos, neg, 2*g-1))
        p = recut(order, cut)
        positives = {i for i, v in enumerate(p) if i < v}
        fixed = [i for i, v in enumerate(p) if i == v]
        low = max(g, len(positives))
        high = min(n-g, len(positives)+len(fixed))
        if low > high:
            continue
        for b in {low, high, rng.randint(low, high)}:
            initial = positives | set(fixed[:b-len(positives)])
            selected = set(initial)
            local = set(arrows)
            inside = len(local & selected)
            if inside > g:
                drop = sorted(local & selected)[:inside-g]
                add = sorted(set(range(n))-local-selected, key=lambda i: abs(p[i]-i))[:inside-g]
            else:
                add = sorted(local-selected)[:g-inside]
                drop = sorted(selected-local, key=lambda i: abs(p[i]-i))[:g-inside]
            selected.difference_update(drop)
            selected.update(add)
            assert len(selected) == b and len(local & selected) == g
            changed = initial ^ selected
            length = sum(abs(i-p[i]) for i in changed)
            blanks = [sorted(set(range(n))-selected)[:g], sorted(p[i] for i in selected)[:g]]
            before = sum(sum(sites)-g*(g-1)//2 for sites in blanks)
            t = abs(n-2*b)
            allowance = (2*(span-1)+t+triangular_root(z) if g == 1
                         else 4*(span-1)+2*t-2+2*triangular_root(z))
            assert before+length <= allowance
            area = sum(depth for band in chart_depths(p, selected, 0) for _, _, depth in band)
            assert area <= b*(n-b)-q+2*length
            largest = max(largest, before+length)
    return largest


def check_fixed_seams(p):
    fixed = [i for i, v in enumerate(p) if i == v]
    if len(fixed) < 8:
        return False
    n, m = len(p), len(p)-len(fixed)
    for direction in (1, -1):
        total_prefix = total_suffix = 0
        for f in fixed:
            oriented = [(direction*(p[(f+direction*i) % n]-f)) % n for i in range(n)]
            assert oriented[0] == 0
            ties = [i for i, v in enumerate(oriented) if i == v]
            total_prefix += ties[5]+1-6
            total_suffix += n-ties[-2]-2
        assert (total_prefix, total_suffix) == (5*m, 2*m)
    return True


def eliminate_rising(upper1, slope1, upper2, slope2):
    """Maximum over real n of the minimum of two opposite-slope lines."""
    assert slope1 > 0 > slope2
    return (upper2*slope1-upper1*slope2)/(slope1-slope2)


def check_constants():
    Q = Fraction
    # The middle-defect bound is strictly below 497 for every real x.
    a, b, c = 6874, -64330, 150682
    assert b*b < 4*a*c
    for x in (2, 7, 20):
        middle = Q(376, 7)+12*x + Q((20-x)*(844+11410*x), 378*(1+x))
        assert 378*(1+x)*(497-middle) == a*x*x+b*x+c
    assert Q(604+14*4, 9)+38*10+12+Q(88+1, 3) == 495
    assert Q(376, 7)+12*36 < 497
    # z>=2500: c1 <= 104+23*sqrt(z)-z; c2 <= 278+45*sqrt(z)-z.
    assert 8*2450+2*1415 < 23000 and 16*2450+4*1415 < 45000
    assert 2450**2 > 6*1000**2 and 1415**2 > 2*1000**2
    assert max(104+23*50-2500, 278+45*50-2500) < 497

    one = widths(1, 2499)
    two = widths(3, 2499)
    assert all(a <= b for a,b in zip(one,one[1:]))
    assert all(a <= b for a,b in zip(two,two[1:]))
    # All threefold intercepts below are kept times 35 until the final division.
    c1 = [35*(4+4*(2*u-1)+2*triangular_root(z)-z)+7*268 for z,u in enumerate(one)]
    c2 = [35*(40+8*(2*u-1)+4*triangular_root(z)-z)+5*124 for z,u in enumerate(two)]
    best = (Q(-1000), 0, 0)
    for j in range(37, 101):
        slope1 = Q(1,30)+Q(1,2*j)
        slope2 = -Q(1,42)+Q(1,2*j)
        slope3 = -Q(1,42)+Q(1,4*j)
        # Weights on the first line in the convex combination with a descending line.
        def weights(other):
            weight = -other/(slope1-other)
            return weight.numerator, weight.denominator
        p, d = weights(slope2)
        s, e = weights(slope3)
        fixed = 5*376+35*12*j
        largest = (-1, 1, 0)
        for z, (A, B) in enumerate(zip(c1, c2)):
            num, den = p*A+(d-p)*B, d
            if j < 100:
                n1 = p*A+(d-p)*(fixed-35*z)
                # Constants have denominator two in the deficient-quota branch.
                n2 = 2*s*A+(e-s)*(2*fixed+35*(90-z))
                if n1*2*e >= n2*d:
                    f_num, f_den = n1, d
                else:
                    f_num, f_den = n2, 2*e
                if f_num*den < num*f_den:
                    num, den = f_num, f_den
            if num*largest[1] > largest[0]*den:
                largest = num, den, z
        num, den, z = largest
        best = max(best, (Q(num,35*den), j, z))
    assert best == (Q(19849,40), 60, 308)
    assert eliminate_rising(Q(c1[308],35), Q(1,30)+Q(1,120),
                            Q(c2[308],35), -Q(1,42)+Q(1,120)) >= best[0]
    print(f'High-defect maximum of the rational bounds {best[0]} at j={best[1]}, Z={best[2]}.')
    print('The middle-defect bound is strictly below 497. The fixed-seam comparison bound is 495.')


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check_constants()
    rng = Random(516)
    total = centered = 0
    peak = 0
    for p in permutations(range(7)):
        peak = max(peak, check_placements(p, rng))
        total += 1
    for _ in range(500):
        n = rng.randrange(16, 91)
        p = list(range(n))
        active = sorted(rng.sample(range(n), rng.randint(2, n)))
        shuffled = list(reversed(active))
        for _ in range(rng.randrange(len(active)+1)):
            a, b = rng.sample(range(len(active)), 2)
            shuffled[a], shuffled[b] = shuffled[b], shuffled[a]
        for i, v in zip(active, shuffled):
            p[i] = v
        peak = max(peak, check_placements(p, rng))
        centered += check_fixed_seams(p)
        total += 1
    print(f'Checked {total:,} labeled diagrams, both local guard counts, '
          f'and both fixed-seam orientations on {centered} larger diagrams (largest S+U {peak}).')


if __name__ == '__main__':
    main()
