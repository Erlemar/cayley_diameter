"""Check the crossing bounds for a permutation after subtracting the fixed half-turn."""
from itertools import combinations, permutations
from math import isqrt
from random import Random

from verify_interval_target_extrema import fast_defect


def rotated(p, b):
    n=len(p)
    return tuple((v-b)%n for v in p)


def interlacings(p, verify_seams=False):
    n=len(p)
    total=0
    by_seam=[0]*n
    minimum_gaps=[]
    for i,j in combinations(range(n),2):
        a,b=p[i],p[j]
        if len({i,j,a,b})<4:
            continue
        # Exactly one endpoint of the second chord is strictly within the first arc.
        if ((j-i)%n < (a-i)%n) == ((b-i)%n < (a-i)%n):
            continue
        total+=1
        if verify_seams:
            ordered=sorted((i,j,a,b))
            gaps=[(ordered[(t+1)%4]-ordered[t])%n for t in range(4)]
            supporting=0
            for seam in range(n):
                if ((i-seam)%n < (a-seam)%n) == ((j-seam)%n < (b-seam)%n):
                    by_seam[seam]+=1
                    supporting+=1
            assert supporting in (gaps[0]+gaps[2],gaps[1]+gaps[3])
            minimum_gaps.append(min(gaps))
    q=fast_defect(p)
    assert q<=n+total and total**2<=8*n*n*q
    if verify_seams:
        assert max(by_seam)<=q
        for g in range(1,n//4+2):
            short=sum(v<g for v in minimum_gaps)
            assert short<=4*n*(g-1)
            assert 2*g*(total-short)<=sum(by_seam)
    return total


def check_widths(p, values, check_all_shifts):
    n=len(p)
    half=n//2
    top=half*(n-half)
    q,crossings=zip(*(values(rotated(p,b)) for b in range(n)))
    scores=[b*(n-b)-q[b] for b in range(n)]
    adjacent=max(scores)
    delta=top-adjacent
    at_half=crossings[half]
    assert top-n-at_half<=adjacent
    assert max(0,at_half-n*(1+n%2))**2<=9*n*n*delta
    if check_all_shifts:
        for b,other in enumerate(crossings):
            r=abs(b-half)
            assert abs(other-at_half)<=n*(r+1)
            if scores[b]==adjacent:
                assert delta-q[b]==top-b*(n-b)
                assert (max(0,r-n%2))**2<=delta-q[b]


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    exhaustive=0
    for n in range(3,9):
        values={p:(fast_defect(p),interlacings(p,True)) for p in permutations(range(n))}
        for p in values:
            check_widths(p,values.__getitem__,True)
        exhaustive+=len(values)
    rng=Random(618)
    random_count=0
    for n in (11,12,17,21,30,41,64):
        for _ in range(18):
            p=list(range(n))
            rng.shuffle(p)
            check_widths(p,lambda v:(fast_defect(v),interlacings(v)),True)
            random_count+=1
    rotations=0
    for n in range(12,141):
        r=isqrt(n)
        p=rotated(tuple(range(n)),-r)
        assert interlacings(p)==n*(r-1)
        rotations+=1
    print('All seams, nearby endpoints, half-turn translation and adjacent deficits:',exhaustive,'exhaustive boards')
    print('Additional permutations with all relative rotations:',random_count)
    print('Rotations exhibiting order n^(3/2) crossings within linear diameter error:',rotations)


if __name__=='__main__':
    main()
