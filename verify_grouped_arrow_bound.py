"""Integer certificate for the unrestricted grouped-arrow estimate."""
from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate, permutations
from math import isqrt
from verify_sliding_arrow_bound import widths

SCALE = 10000
FIRST_SIZE = 90000
LARGE_SIZE = 185000
LIMIT = 256**2


def ceil_root(x):
    a = isqrt(x)
    return a + (a*a < x)


def width(k, j):
    # In (516) take the smaller crossing count x first, so x <= j/2.
    b = k-1
    upper = 4*b+3+isqrt(24*j+6*b*b+3)
    if 2*j+1 >= b*b:
        roots = ceil_root(4*(b*b+2*j)*SCALE**2) + ceil_root((1+4*j)*SCALE**2)
        upper = min(upper, 4*b+3+roots//SCALE)
    return 2*(upper//2)


def prices(j):
    tri = (1+isqrt(1+8*j))//2
    four = 49 + 8*(width(4, j)-1) + 4*tri
    # Round the full expression up once. 88/9+40 = 49+7/9.
    four += 1
    eight = min(((32*r+38)*width(8*r, j)+r-1)//r-128*r for r in range(1, 5))
    eight += 387 + ceil_root(128*j)
    return four-j, eight-j


def repair_ok(n, f, budget, sn, sd):
    return (9*sd*f*f + 3476*sd*n - 9*sn*n*f + 1892*sd*f
            <= 18*sd*budget*f)


def numerical_bound(sn, sd):
    entries = sorted((45*(b-a), a, b) for a, b in map(prices, range(LIMIT)))
    cutoffs = [row[0] for row in entries]
    prefix = list(accumulate((row[2] for row in entries), max))
    suffix = list(accumulate((row[1] for row in reversed(entries)), max))[::-1]
    eight_max = prefix[-1]
    assert eight_max < 16950

    drift = (Fraction(2, 15)-Fraction(sn, sd))/2
    dn, dd = drift.numerator, drift.denominator
    def check(n, budget, upper):
        # Upper is in units of 1/45 at the original slope.
        low = (90*dd*budget - 2*dd*upper - 90*dn*n)//(45*dd)
        if low < 0:
            return False
        return sd*(low+1) > sn*n or repair_ok(n, low+1, budget, sn, sd)

    largest = 0
    witness = None
    for n in range(FIRST_SIZE, LARGE_SIZE):
        index = bisect_right(cutoffs, 5*n)
        choices = []
        if index:
            choices.append(45*prefix[index-1]-3*n)
        if index < len(entries):
            choices.append(45*suffix[index]+2*n)
        upper = max(choices)
        if n in (FIRST_SIZE, 136902, 136910, 138240, LARGE_SIZE-1):
            assert upper == max(min(45*a+2*n, 45*b-3*n) for _,a,b in entries)
        if check(n, 3*largest, upper) and largest >= 520:
            continue
        lo, hi = max(520, largest), 3382
        while lo < hi:
            mid = (lo+hi)//2
            if check(n, 3*mid, upper):
                hi = mid
            else:
                lo = mid+1
        assert check(n, 3*lo, upper)
        if lo > largest:
            largest, witness = lo, n
    if Fraction(sn, sd) >= Fraction(17, 128):
        tail_fixed = 3000
    elif Fraction(sn, sd) >= Fraction(1, 8):
        tail_fixed = 3200
    else:
        tail_fixed = 3250
    assert 2*sd*(tail_fixed//2+eight_max-3*largest) <= sn*LARGE_SIZE
    assert repair_ok(LARGE_SIZE, tail_fixed, 3*largest, sn, sd)
    assert 2*sd*1738 < 9*tail_fixed*sn
    assert 1738*sd+946*sn < 2000*9*sn
    assert 18*1600*sd+FIRST_SIZE*(11*sd-9*(sd+sn)) < 54*largest*sd
    assert (FIRST_SIZE//128-8)**2 >= 81*FIRST_SIZE//16
    print('S', str(sn)+'/'+str(sd), 'uniform additive constant', largest, 'first size needing it', witness,
          'eight-arrow price before the size term', eight_max)
    return largest


def check_shortcuts():
    # Apply the original-arrow transpositions for each selected directed path.
    total = 0
    for n in range(2, 8):
        deficits = {}
        for p in permutations(range(n)):
            m = sum(i != v for i,v in enumerate(p))
            q = sum(abs(i-v) for i,v in enumerate(p))-sum(
                u>v for i,u in enumerate(p) for v in p[i+1:])
            deficits[p] = q-(m+1)//2
        for p in deficits:
            for mask in range(1, 1 << n):
                edges = {i: v for i, v in enumerate(p) if mask >> i & 1}
                targets = set(edges.values())
                pending = set(edges)
                result = list(range(n))
                for start in [s for s in edges if s not in targets] + list(edges):
                    if start not in pending:
                        continue
                    path, i = [start], start
                    while i in pending:
                        pending.remove(i)
                        i = edges[i]
                        if i != start:
                            path.append(i)
                    for a, b in zip(path, path[1:]):
                        result[a], result[b] = result[b], result[a]
                inv = [0]*n
                for i, v in enumerate(result):
                    inv[v] = i
                fixed = tuple(inv[v] for v in p)
                assert all(fixed[i] == i for i in edges)
                assert deficits[fixed] <= deficits[p]
                sequential = list(p)
                for i in edges:
                    j = sequential.index(i)
                    sequential[i], sequential[j] = sequential[j], sequential[i]
                assert tuple(sequential) == fixed
                total += 1
    print('Exhaustive shortcut factorizations', total)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for k in (4,8,16,24,32):
        exact = widths(k-1, 160)
        assert all(2*w <= width(k,j) for j,w in enumerate(exact))
    assert numerical_bound(2, 15) == 2090
    assert numerical_bound(17, 128) == 2102
    assert numerical_bound(1, 8) == 2285
    assert numerical_bound(3, 25) == 2406
    check_shortcuts()
