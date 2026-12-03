"""Generate the finite tests for permutations commuting with rotation by three.

Pipe standard output into verify_period_three_batches. Counts and large-size
checks go to standard error. All displacements and positions are zero-based.
"""
from functools import cache
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

from verify_period_two import allowance
from wrapped4_paired_blocks import replay


BASE = Path(__file__).resolve().parent
TRIPLE_ORDERS = {(0,0,3), (0,1,-1), (0,-2,2)}


def local_orders():
    prices = {}
    for line in (BASE/'period_three_batches.txt').read_text().splitlines():
        order, path = line.split('|')
        order = tuple(map(int,order.split()))
        path = tuple(map(int,path.split()))
        assert replay(order,path,False) == list(range(len(order)))
        inversions = sum(x > y for i,x in enumerate(order) for y in order[i+1:])
        prices[order] = 3*len(path)-inversions
    return prices


def terminal(delta, mask, repeats, back, start):
    """Relative order for the next complete batch after all earlier requests."""
    inverse = [None]*3
    for j,shift in enumerate(delta):
        inverse[(j+shift)%3] = -shift
    assert None not in inverse
    def target(i):
        return i+delta[i%3]
    def source(v):
        return v+inverse[v%3]
    interval = range(start,start+6*repeats)
    if back:
        desired = [target(i) for i in interval if not mask[i%6]]
        def removed(v):
            i = source(v)
            return not mask[i%6] and i < start
    else:
        desired = [source(v) for v in interval if mask[source(v)%6]]
        def removed(i):
            return mask[i%6] and target(i) < start
    assert len(desired) == 3*repeats
    rank = {cell:i for i,cell in enumerate(desired)}
    next_blank = len(desired)
    out = []
    for cell in range(min(desired), max(desired)+1):
        if removed(cell):
            continue
        if cell in rank:
            out.append(rank[cell])
        else:
            out.append(next_blank)
            next_blank += 1
    return tuple(out)


def patterns(bound):
    """Normalize a fixed residue to zero. Reflect the single moving residue to a positive shift."""
    for shift in range(3,bound+1,3):
        yield (0,0,shift)
    for x in range(-bound,bound+1):
        if not x:
            continue
        radius = bound-abs(x)
        for y in range(-radius,radius+1):
            if y and len({0,(1+x)%3,(2+y)%3}) == 3:
                yield (0,x,y)


def chart(delta, repeats):
    n = 3*repeats
    offsets = [v%n for v in delta]
    winding = sum(offsets)//3
    targets = [i+v for i,v in enumerate(offsets)]
    length = sum(abs((targets[j]-targets[i])//3) for j in range(3) for i in range(j))
    q = winding*(n-winding)-repeats*length
    positive = repeats*sum(v != 0 for v in offsets)-winding
    return q,positive


def choose_batches(delta, prices):
    fixed = [i for i in range(6) if delta[i%3] == 0]
    positive = [int(delta[i%3]>0) for i in range(6)]
    options = []
    for chosen in combinations(fixed,3-sum(positive)):
        mask = positive.copy()
        for j in chosen:
            mask[j] = 1
        pair = []
        for back in (False,True):
            ways = []
            for r in range(1,7):
                for start in range(6):
                    order = terminal(delta,mask,r,back,start)
                    if order in prices:
                        e = prices[order]
                        ways.append((Fraction(e,2*r),r,start,e))
            if not ways:
                break
            pair.append(min(ways))
        if len(pair) == 2:
            options.append((sum(a[0] for a in pair),sum(a[1] for a in pair),tuple(mask),pair))
    return min(options)


def large_patterns():
    prices = local_orders()
    bank = {}
    counts = [0]*6
    for delta in patterns(51):
        if delta.count(0) == 1 and not min(delta) < 0 < max(delta):
            continue
        slope = chart(delta,101)[0]-chart(delta,100)[0]
        if slope > 5:
            continue
        assert 1 <= slope and max(map(abs,delta)) <= 15 and abs(sum(delta)//3) <= 5
        counts[slope] += 1
        if slope == 1:
            assert delta in TRIPLE_ORDERS
            continue
        row = choose_batches(delta,prices)
        assert row[0] <= slope-Fraction(1,2)
        bank[delta] = row
    assert counts == [0,3,7,11,15,19]
    return bank


@cache
def end_allowance(missing):
    return max(allowance(i)+allowance(missing-i) for i in range(missing+1))


def protected_cost(delta, repeats, b, row, positive):
    n = 3*repeats
    _,_,mask,bands = row
    fixed_base = repeats//2 + sum(mask[j] for j in range(n%6) if delta[j%3] == 0)
    change = b-positive-fixed_base
    reach = max(map(abs,delta))
    left = 6*abs(change)+2*reach
    right = n-2*reach
    if left >= right:
        return allowance(b)+allowance(n-b)
    cost = 0
    for back, (_,r,phase,e) in enumerate(bands):
        start = left+(phase-left)%6
        batches = max(0,(right-start)//(6*r))
        missing = (n-b if back else b)-3*r*batches
        cost += e*batches+end_allowance(missing)
    return cost


def finite_inputs():
    bank = large_patterns()
    for m in range(7,800):
        n = 3*m
        cap = (n*n//4+4)//3
        uniform = (16*n+220)//9
        for delta in patterns(50+136//m):
            if max(map(abs,delta)) > n//2 or delta in TRIPLE_ORDERS:
                continue
            q,positive = chart(delta,m)
            if q >= uniform:
                continue
            width = isqrt(4*(uniform-q)+8)
            first = max(positive,(n-width)//2)
            last = min(positive+delta.count(0)*m,(n+width)//2)
            for b in range(first,last+1):
                adjacent = b*(n-b)-q
                limit = cap-((cap-adjacent)%2)
                budget = 3*(limit+2)-1-adjacent
                if allowance(b)+allowance(n-b) <= budget:
                    continue
                if delta in bank and protected_cost(delta,m,b,bank[delta],positive) <= budget:
                    continue
                yield m,*delta,b


if __name__ == '__main__':
    total = 0
    for chart_row in finite_inputs():
        print(*chart_row)
        total += 1
    assert total == 53317
    print('Verified the 52 periodic batch rates and generated',total,'finite charts.',file=sys.stderr)
