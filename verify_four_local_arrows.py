"""Check the four-blank construction and constants in the explicit diameter bound."""

from fractions import Fraction as Q
from itertools import permutations
from math import isqrt
from random import Random

from verify_guarded_charts import chart_depths, defect, recut


def four_arrows(order, z):
    n = len(order)
    u = 14+isqrt(6*z)
    k = max(1, n//u)
    width = min(n, 2*((n+k-1)//k))
    assert width <= 3*u
    ends = [j*n//k for j in range(k+1)]
    for start, stop in zip(ends, ends[2:] if k>1 else [n]):
        local = [i-start for i in range(start, stop) if start <= order[i] < stop]
        if len(local) >= 4:
            return recut(order, start), local[:4], width
    raise AssertionError('Two consecutive bins must contain four arrows')


def check_one(order, rng):
    n = len(order)
    m = sum(i != t for i, t in enumerate(order))
    q = defect(order)
    z = q-(m+1)//2
    p, local, w = four_arrows(order, z)
    positive = {i for i, v in enumerate(p) if i<v}
    fixed = [i for i, v in enumerate(p) if i==v]
    first, last = max(2, len(positive)), min(n-2, len(positive)+len(fixed))
    if first > last:
        return 0
    b = rng.randint(first, last)
    before = positive | set(rng.sample(fixed, b-len(positive)))
    chosen = before.copy()
    picked = [i for i in local if i in before]
    unpicked = [i for i in local if i not in before]
    j = abs(2-len(picked))
    if j:
        give = picked if len(picked)>2 else unpicked
        formerly_in = len(picked)<2
        outside = sorted((i for i in range(n) if i not in local and (i in before)==formerly_in),
                         key=lambda i: abs(i-p[i]))
        assert len(outside) >= j
        chosen.symmetric_difference_update(give[:j]+outside[:j])
        assert max(abs(i-p[i]) for i in outside[:j]) <= abs(n-2*b)+2+(1+isqrt(1+8*z))//2
    assert len(chosen) == b and sum(i in chosen for i in local) == 2
    winding = sum(abs(p[i]-i) for i in before^chosen)
    blanks = sorted(set(range(n))-chosen)[:2]+sorted(p[i] for i in chosen)[:2]
    assert sum(blanks)+winding <= 4*(w-1)+2*(abs(2*b-n)+2+(1+isqrt(1+8*z))//2)
    area = sum(r for band in chart_depths(p,chosen,0) for _,_,r in band)
    assert area <= b*(n-b)-q+2*winding
    return 1


def constants():
    # The irrational contribution is 96 sqrt(3).
    remainder = 1440-Q(124,7)-52-328-4-872
    assert remainder>0 and remainder**2 > 3*96**2
    assert Q(9,14)+Q(1,42)==Q(2,3)
    assert Q(8,7)-Q(10,21)==Q(2,3)
    assert 12*(1800-264)==18432
    assert Q(604+1738*4,9) < 840
    assert Q(604+1738*20,9)-Q(18432,7) < 1800
    assert Q(124,7)+28+504+12+21+8+1 < 600
    assert 12+22*72+20+Q(128,3)+2 < 1700
    assert all(4*t-t*t//4 <=16 and Q(9*t,2)-t*t//4 <=21 for t in range(30))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    constants()
    rng = Random(463)
    tested = sum(check_one(p, rng) for p in permutations(range(8)))
    long = 0
    for _ in range(360):
        n = rng.randint(30, 220)
        p = list(range(n))
        if rng.randrange(2):
            rng.shuffle(p)
        else:
            for _ in range(rng.randrange(1,n//6)):
                a,b = rng.sample(range(n), 2)
                p[a],p[b] = p[b],p[a]
        long += check_one(p, rng)
    print(f'Checked {tested:,} eight-site and {long} larger quota assignments, '
          'all four blank positions, both adjacent areas and the finite constants.')
