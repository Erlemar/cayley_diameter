"""Verify the adjacent maximum and physical sharp-cap test for separated translated blocks."""
from itertools import combinations
from math import comb, isqrt
from random import Random

from verify_binary_adjacent_maxima import adjacent_bfs
from verify_partial_adjacent_maxima import complete_defect


def loss(n,k,e,copies):
    h,odd=divmod(n,2)
    d=h-e
    return min(d*(d+odd),copies*comb(k+1,2))


def gap_needed(n,k,e,copies):
    return k+n//2-e+isqrt(loss(n,k,e,copies))+n%2


def forced(n,k,e,starts):
    return [((s+i)%n,(s+i+e)%n) for s in starts for i in range(k)]


def greatest_score(n,pins):
    best=-1
    for b in sorted(range(n),key=lambda b:-b*(n-b)):
        area=b*(n-b)
        if area<=best:
            break
        q,_=complete_defect(n,[(r,(x-b)%n) for r,x in pins])
        best=max(best,area-q)
    return best


def gap(n,starts):
    return min((b-a)%n for a,b in zip(starts,starts[1:]+starts[:1]))


def physical_cap(n,deficit):
    """Floor the real radical bound by integer comparison."""
    assert n>=12 and deficit>=1
    return (45*(n*n//4-deficit)+67*n+1046+isqrt(169*(4*deficit+n%2)))//135


def antipodal_defect(h,k,s,odd):
    if s<=k:
        return 2*k*s-s*(s-1)
    if s<=h-k:
        return k*(k+1)
    return k*(k+1) if odd else k*k+h-s


def antipodal_controls():
    cases=0
    for n in range(4,91):
        h,odd=divmod(n,2)
        for k in range(1,h//2+1):
            by_width=[]
            for s in range(h+1):
                q=antipodal_defect(h,k,s,odd)
                if n<=27 or (k in {1,h//2} and n%8 in (0,1)):
                    for shift in {s,(-s)%n}:
                        pins=forced(n,k,shift,[0,h])
                        observed,witness=complete_defect(n,pins)
                        assert observed==q and all(witness[r]==x for r,x in pins)
                        cases+=1
                by_width.append(q)
            for e in range(h+1):
                best=max(b*(n-b)-by_width[min((e-b)%n,(b-e)%n)] for b in range(n))
                d=h-e
                floor_cost=k*(k+1) if odd else k*k+min(k,e)
                assert best==h*(h+odd)-min(d*(d+odd),floor_cost)
    for n in (20,21,32,33,100,101):
        h,odd=divmod(n,2)
        for a in range(n):
            for t in range(n):
                def radius(x):
                    e=(x+t)%n
                    return h-min(e,n-e)
                assert max(radius(0),radius(a)) >= (min(a,n-a)-odd+1)//2
    assert physical_cap(1000,40**2)==83_311
    assert physical_cap(1000,40**2-70)==83_334
    print('Antipodal widths independently minimized',cases,flush=True)


def small_controls():
    seen=0
    for n in range(4,9):
        distance=adjacent_bfs(n)
        for copies in range(2,5):
            for starts in combinations(range(n),copies):
                if starts[0]!=0:
                    continue
                for k in range(1,gap(n,starts)+1):
                    for e in range(n//2+1):
                        if gap(n,starts)<gap_needed(n,k,e,copies):
                            continue
                        pins=forced(n,k,e,starts)
                        expected=n*n//4-loss(n,k,e,copies)
                        assert greatest_score(n,pins)==expected
                        assert max(d for p,d in distance.items() if all(p[r]==x for r,x in pins))==expected
                        seen+=1
        if n%2==0:
            # Near the opposite side of the relative chart the two forced
            # arrows can be the two ends of a single diametrical transposition.
            assert greatest_score(n,[(0,0),(n//2,n//2)])==n*n//4-1
    print('Complete small-circle comparisons',seen,flush=True)


def larger_controls():
    rng=Random(729021)
    sides=set()
    for run in range(240):
        copies=rng.randrange(2,7)
        k=rng.randrange(1,10)
        d=rng.randrange(0,3*k+1)
        odd=run%2
        L=min(d*(d+odd),copies*comb(k+1,2))
        gaps=[k+d+isqrt(L)+odd+rng.randrange(0,5) for _ in range(copies)]
        gaps[-1]+=(odd-sum(gaps))%2
        n=sum(gaps)
        starts=[0]
        for length in gaps[:-1]:
            starts.append(starts[-1]+length)
        e=n//2-d
        assert e>=0 and gap(n,starts)>=gap_needed(n,k,e,copies)
        pins=forced(n,k,e,starts)
        assert greatest_score(n,pins)==n*n//4-L
        sides.add((odd,d*(d+odd)<=copies*comb(k+1,2)))
    assert len(sides)==4
    assert gap_needed(1000,40,460,2)==120
    assert physical_cap(1000,1600)==83_311
    assert physical_cap(1000,1600-70)==83_334
    assert physical_cap(1000,1600-71)==83_335
    print('Verified 240 independently optimized layouts and the 1000-site bounds.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    small_controls()
    antipodal_controls()
    larger_controls()
