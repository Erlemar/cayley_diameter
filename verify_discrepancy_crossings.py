"""Verify two discrepancy estimates for the wrapped four-cycle upper bound."""
from fractions import Fraction
from itertools import permutations
from random import Random

from verify_interval_discrepancy import errors
from verify_interval_target_extrema import fast_defect


def crossing_bound(n, scaled_discrepancy, k=None):
    """Lower bound on relative defect, with discrepancy measured in units of 1/n."""
    if k is None:
        k = (n + 2) // 4
    excess = max(0, k * (n - 2 * k) - 2 * scaled_discrepancy)
    return Fraction(excess * excess, 2 * n * n)


def row_error(n, u, oscillation):
    # The actual row oscillation is oscillation/n.
    weight = u * (n - u)
    return Fraction(4 * oscillation * weight - oscillation**2, 2 * n * weight)


def row_bound(n, scaled_discrepancy):
    error = sum(row_error(n, u, min(scaled_discrepancy, u * (n - u)))
                for u in range(1, n))
    return Fraction(n*n - 1, 12) - error


def physical_upper(n, defect):
    """Use the integer relative defect at each width and optimize (109) and (312)."""
    overhead = min(Fraction(16*n + 204, 9),
                   Fraction(67*n + 1046 + 13*(n % 2), 45))
    integer_defect = -((-defect.numerator) // defect.denominator)
    return (n*n//4 - integer_defect + overhead) // 3


def integer_threshold(n, lower):
    cap = (n*n//4 + 4) // 3
    lo, hi = -1, n//4 + 1
    while hi-lo > 1:
        trial = (hi+lo)//2
        if physical_upper(n, lower(n, n*trial)) <= cap:
            lo = trial
        else:
            hi = trial
    return lo


def check_rows():
    total = 0
    for n in range(2, 15):
        for mask in range(1, (1 << n)-1):
            u = mask.bit_count()
            row = [n*(mask & ((1 << j)-1)).bit_count() - j*u for j in range(n)]
            osc = max(row)-min(row)
            # The integral mean agrees with the average of the n equally spaced heights.
            needed = n * osc**2
            denominator = 2*u*(n-u)
            assert denominator * (sum(row)-n*min(row)) >= needed
            assert denominator * (n*max(row)-sum(row)) >= needed
            assert osc <= u*(n-u)
            total += 1
    return total


def check_board(p):
    n = len(p)
    discrepancy = max(max(row)-min(row) for row in errors(p))
    q = fast_defect(p)
    for k in range(1, (n-1)//2+1):
        left = sorted(y for y in p[:k] if k <= y < n-k)
        right = sorted(y for y in p[n-k:] if k <= y < n-k)
        crossings = sum(y < x for x in left for y in right)
        assert 2*n*n*crossings >= max(0, k*(n-2*k)-2*discrepancy)**2
        assert q >= crossings
    return discrepancy


def check():
    if not __debug__:
        raise SystemExit('Run without -O.')
    print('Binary prefix rows', check_rows())
    checked = 0
    for n in range(2, 9):
        for p in permutations(range(n)):
            check_board(p)
            checked += 1
    rng = Random(609613)
    widths = 0
    for n in range(9, 35):
        for _ in range(12):
            p = list(range(n))
            rng.shuffle(p)
            discrepancy = check_board(p)
            row = row_bound(n, discrepancy)
            crossing = crossing_bound(n, discrepancy)
            for b in range(n):
                y = [(v-b) % n for v in p]
                assert fast_defect(y) >= max(row, crossing)
                widths += 1
            checked += 1
    print('Labeled boards', checked, 'additional relative widths', widths)
    for n in (100, 1000, 10000, 1000000):
        previous = lambda size, value: Fraction(size*size-1, 12) - Fraction(2*(size-1)*value, size)
        cut = integer_threshold(n, crossing_bound)
        old = integer_threshold(n, previous)
        if n <= 1000:
            rows = integer_threshold(n, row_bound)
            print(n, 'integer discrepancy sufficient by (604), rows, crossings', old, rows, cut)
        else:
            print(n, 'integer discrepancy sufficient by (604), crossings', old, cut)


if __name__ == '__main__':
    check()
