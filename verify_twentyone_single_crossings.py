"""Certify four-turn maxima for 21-site binary interval classes with one arbitrary exchange."""
from functools import lru_cache
from collections import defaultdict
from itertools import product
import sys

from verify_scattered_single import (bridges, compose, costs, inverse, linear_radius,
                                     minimum_sum, pivot_cost, reflected, signed_max,
                                     tail_orders, transports)


def board_from_cores(a, depths, u, v):
    s,t,k,l = depths
    left, right = list(range(a-1,-1,-1)), list(range(a,21))
    low = [i for i in left if i!=left[t]]
    high = [i for i in right if i!=right[l]]
    one, two = iter(low[j] for j in u), iter(high[j] for j in v)
    x = [0]*21
    for j,i in enumerate(left):
        x[i] = right[l] if j==s else next(one)
    for j,i in enumerate(right):
        x[i] = left[t] if j==k else next(two)
    assert sorted(x)==list(range(21))
    return x


def has_previous_terminal(x, allow_ten_crossing):
    for w in (9,10):
        for start in range(21):
            arc = {(start+i)%21 for i in range(w)}
            ranks = {x[i] for i in arc}
            if allow_ten_crossing and w==10 and len(ranks-arc)<=1:
                return True
            if any(ranks=={(i+j)%21 for i in arc} for j in range(-3,4)):
                return True
    return False


def verify(census, a, cap):
    b = 21-a
    banks = {}
    for w in (a-1,b-1):
        for price, orders in tail_orders(census,w,linear_radius(w)-3).items():
            banks[w,price] = orders

    @lru_cache(None)
    def kernel(w, sign, start, end, before, after, opposite, reductions):
        if opposite:
            start, end = w-1-start, w-1-end
        high = signed_max(w-1,sign)
        low = high-2*(reductions-1)
        prices = range(low, high+1, 2)
        assert low >= linear_radius(w-1)-3
        src = transports(w,start,before)
        dest = transports(w,end,after)
        backwards = inverse(src[0])
        possible = {compose(dest[0],compose(v,backwards)):price for price in prices
                    for v in banks[w-1,price]}
        for s in src:
            for t in dest:
                inv = inverse(t)
                updated = {}
                for u, price in possible.items():
                    child = compose(inv,compose(u,s))
                    for k in prices:
                        if child in banks[w-1,k]:
                            updated[u] = min(price,k)
                            break
                possible = updated
                if not possible:
                    return {}
        return {reflected(u):price for u,price in possible.items()} if opposite else possible

    extra = 0

    def check(d, signs, max_core_price):
        nonlocal extra
        plans = []
        for opposite in (False, True):
            observed = tuple(w-1-x for x,w in zip(d,(a,a,b,b))) if opposite else d
            for pa,pb in bridges():
                toll = 1+sum(pivot_cost(i-j) for i,j in zip(observed,pa+pb))
                reductions = (toll+max_core_price-cap+1)//2
                if reductions <= 0:
                    return 0
                if reductions <= 2:
                    plans.append((reductions,opposite,pa,pb,toll))
        possible = [None,None]
        maps = []
        for reductions,opposite,pa,pb,toll in sorted(plans):
            local = []
            for i,(w,endpoint) in enumerate(((a,pa),(b,pb))):
                prices = kernel(w,signs[i],*d[2*i:2*i+2],*endpoint,opposite,reductions)
                possible[i] = set(prices) if possible[i] is None else possible[i] & prices.keys()
                if not possible[i]:
                    return 0
                local.append(prices)
            maps.append((toll,*local))
        assert all(group is not None for group in possible)
        signatures = [defaultdict(list),defaultdict(list)]
        for side in (0,1):
            for u in possible[side]:
                profile = tuple(row[side+1][u] for row in maps)
                signatures[side][profile].append(u)
        tolls = [row[0] for row in maps]
        for first,left in signatures[0].items():
            for second,right in signatures[1].items():
                if any(t+u+v<=cap for t,u,v in zip(tolls,first,second)):
                    continue
                for u,v in product(left,right):
                    assert has_previous_terminal(board_from_cores(a,d,u,v),a==9)
                    extra += 1
        return len(possible[0])*len(possible[1])

    classes = joints = 0
    for s,t,k,l in product(range(a), range(a), range(b), range(b)):
        toll = 1+min(minimum_sum(costs(0,s,t),costs(1,k,l)),
                     minimum_sum(costs(0,a-1-s,a-1-t),costs(1,b-1-k,b-1-l)))
        if toll+linear_radius(a-1)+linear_radius(b-1) <= cap:
            continue
        for p,q in product(range(2), repeat=2):
            max_core_price = signed_max(a-1,p)+signed_max(b-1,q)
            if toll+max_core_price > cap:
                classes += 1
                joints += check((s,t,k,l),(p,q),max_core_price)
    kernel.cache_clear()
    return classes,joints,extra


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Pass the executable built from two_cut_census.cpp.')
    for width in (10,9):
        classes,joints,extra = verify(sys.argv[1],width,35)
        assert (classes,joints,extra)=={10:(12544,520892,0),9:(11606,1805686,98)}[width]
        print(f'Width {width}: certified both parity maxima (34,35) across {classes:,} depth '
              f'and parity choices above the raw budget and {joints:,} final pairs. '
              f'{extra:,} used a previously certified interval.',flush=True)
