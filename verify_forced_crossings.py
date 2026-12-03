"""Check forced crossings and four-cycle upper bounds for a common displacement."""
from itertools import combinations, permutations
from math import isqrt


def pairs(k):
    return k*(k-1)//2


def equal_bucket_pairs(items, buckets):
    small, extra = divmod(items, buckets)
    return buckets*pairs(small) + extra*small


def ceiling_sqrt(value):
    return 0 if not value else 1+isqrt(value-1)


def seam_floor(n, b, f):
    """Split the starts into consecutive groups of at most b with one wrap direction."""
    if not b:
        return 0
    full, last = divmod(n, b)
    if not last or last < f//(full+1):
        return pairs(last) + equal_bucket_pairs(f-last, full)
    return equal_bucket_pairs(f, full+1)


def mean_floor(n, b, f):
    """Use the mean square of the occupancy of a sliding b-site interval."""
    if not b:
        return 0
    numerator = equal_bucket_pairs(b*f, n)
    return (numerator+b-1)//b


def forced_pairs(n, starts, b):
    """Literal, strictly interlacing arrows of the same direction at seam zero."""
    arrows = [(i, (i+b) % n) for i in starts]
    return sum((v-i)*(w-j) > 0 and
               ((min(i, v) < j < max(i, v)) != (min(i, v) < w < max(i, v))) and
               len({i, v, j, w}) == 4
               for (i, v), (j, w) in combinations(arrows, 2))


def check_cuts():
    count = 0
    for n in range(2, 12):
        for b in range(1, n//2+1):
            for mask in range(1 << n):
                sites = tuple(i for i in range(n) if mask >> i & 1)
                f = len(sites)
                numerator = sum(n-2*d for i,j in combinations(sites, 2)
                                if (d := min(j-i, n-j+i)) < b)
                literal = [forced_pairs(n, [(i+k) % n for i in sites], b) for k in range(n)]
                assert sum(literal) == numerator
                assert min(literal) >= seam_floor(n, b, f)
                assert max(literal) >= mean_floor(n, b, f)
                for r in range(2, 5):
                    # The last bin may extend beyond b. Charge missing pairs to those seams.
                    k = max(0, n-r*b)
                    if k > b:
                        continue
                    failure = sum(max(0, equal_bucket_pairs(f, r)-z) for z in literal)
                    assert failure <= 2*k*pairs(f)
                count += n
    print('Labeled fixed-set seams checked', count, flush=True)


def candidate(n, f, shift=0, radius=0):
    """Return an ordinary width and support still open under the finite test, if any."""
    tmax = n*n//4
    target = (tmax+4)//3
    changed = 2*f if radius else 0
    error = f*max(0, 2*radius-1)
    for s in range(n):
        area = s*(n-s)
        width = min(s, n-s)
        t = n-2*width
        delta = (s-shift) % n
        b = min(delta, n-delta)
        z = seam_floor(n, b, f)
        zmax = max(z, mean_floor(n, b, f))
        # The two unconditional physical bounds are (109) and (312).
        base = min((9*area+16*(n-1)+220)//27,
                   (45*area+67*n+1046+13*t)//135)
        if base <= target:
            continue
        first = f if b > radius else 0
        last = n-1 if b or radius else n-f
        for m in range(first, last+1):
            F = n-m
            if m < 2:
                # A pure rotation has the physical word from (53).
                continue
            # Every strict arrow population is at most m-1 and at most q-z.
            corrected_support = max(f if b else 0, m-changed)
            initial = max((m+1)//2, (corrected_support+1)//2 + zmax-error)
            cost = min((9*(area-initial)+16*(n-1)+220)//27,
                       (45*(area-initial)+67*n+1046+13*t)//135)
            if cost <= target:
                continue
            for low, high in ((0, 0), (1, 1), (2, 3), (4, n)):
                # The least quota over all seams is in [low,high].
                if width < low or F < 2*low:
                    continue
                if high < n and m-1 < width-high:
                    continue
                q = max(initial, width-high+max(0, z-error-changed)) if high < n else initial
                a = area-q
                price = min((9*a+16*(n-1)+220)//27, (45*a+67*n+1046+13*t)//135)
                if F >= 3:
                    price = min(price, (63*a+92*n+2098+20*t+126*(m//F))//189)
                if low >= 1:
                    price = min(price, (5*a+6*n+192+10*(m//F))//15)
                elif F >= 2 and width >= 1:
                    y = q-width
                    repair = 2*t + (1+ceiling_sqrt(1+8*y) if y >= 2 else y+4)
                    price = min(price, (5*(a+repair)+6*n+192+10*(m//F))//15)
                if F >= 4 and width >= 2:
                    repair = 0
                    if low < 2:
                        y = q-width+1
                        repair = 4*t+8+(ceiling_sqrt(32*y) if y >= 8 else y+8)
                    ends = 412 if width >= 4 else 484
                    price = min(price, ((9*(a+repair)+10*n+ends)*F+108*m)//(27*F))
                if low >= 4 and F > 8:
                    fixed_pairs = max(0, F-m-11)
                    price = min(price, ((9*(a+n)-3*fixed_pairs+604)*F+1738*m)//(27*F))
                if price > target:
                    return s, m, low, price
    return None


def check_descents():
    # A double closing after a nonempty fixed gap forces a source descent.
    from verify_guarded_charts import chart_depths
    count = 0
    for n in range(2, 9):
        for tail in permutations(range(1, n)):
            p = (0, *tail)
            fixed = [i for i, v in enumerate(p) if i == v]
            m = n-len(fixed)
            if not m:
                continue
            inv = [0]*n
            for i, v in enumerate(p):
                inv[v] = i
            h = sum((i-v)*(inv[i]-i)>0 for i, v in enumerate(p))
            adjacent_fixed = sum(p[i] == i and p[i-1] == (i-1) % n for i in range(n))
            strict_up = {i for i, v in enumerate(p) if i < v}
            for mask in range(1 << len(fixed)):
                selected = strict_up | {i for j, i in enumerate(fixed) if mask >> j & 1}
                rows = chart_depths(p, selected, 0)
                descents = sum(a[1] > b[1] for row in rows
                               for a,b in zip(row, row[1:]))
                assert 2*(adjacent_fixed+descents) >= 2*n-3*m-h
                count += 1
    print('Independently colored ordinary charts checked', count, flush=True)


def check_prescriptions():
    """Compute Q and all strict populations directly on small complete boards."""
    from verify_fixed_label_bound import circle_length, q_value
    count = 0
    for n in range(3, 8):
        for p in permutations(range(n)):
            for s in range(n):
                relative = [(v-s) % n for v in p]
                m = sum(i != v for i, v in enumerate(relative))
                q = q_value(relative)
                strict = max(sum((v-cut) % n > (i-cut) % n for i, v in enumerate(relative))
                             for cut in range(n))
                strict = max(strict, max(sum((v-cut) % n < (i-cut) % n
                                             for i, v in enumerate(relative)) for cut in range(n)))
                for shift in range(n):
                    b = circle_length(n, s, shift)
                    errors = [circle_length(n, v, i+shift) for i, v in enumerate(p)]
                    for w in (0, 1, 2):
                        f = sum(e <= w for e in errors)
                        changed = 2*sum(0 < e <= w for e in errors)
                        cost = sum(2*e-1 for e in errors if 0 < e <= w)
                        z = seam_floor(n, b, f)
                        m0 = max(f if b else 0, m-changed)
                        assert q >= (m0+1)//2 + max(z, mean_floor(n, b, f))-cost
                        assert q >= strict + max(0, z-cost-changed)
                        assert b <= w or m >= f
                        count += 1
    print('Width, displacement and error-radius checks', count, flush=True)


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int)
    parser.add_argument('--shift', type=int, default=0)
    parser.add_argument('--radius', type=int, default=0)
    args = parser.parse_args()
    if args.size is None:
        check_descents()
        check_cuts()
        check_prescriptions()
    else:
        n = args.size
        assert n >= 12 and args.radius >= 0
        lo, hi = 0, n
        while lo < hi:
            mid = (lo+hi)//2
            if candidate(n, mid, args.shift, args.radius) is None:
                hi = mid
            else:
                lo = mid+1
        witness = candidate(n, hi, args.shift, args.radius)
        print('Size', n, 'shift', args.shift, 'radius', args.radius,
              'sufficient labels', hi if witness is None else None,
              'four-turn cap', (n*n//4+4)//3, flush=True)
