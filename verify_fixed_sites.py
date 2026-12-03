"""Check the conditional adjacent diameter and its constructive four-cycle bound."""
from itertools import combinations, permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_layers import band_budget


def two_part(p, b):
    n=len(p)
    s=[(v-b)%n for v in p]
    inv=sum(x>y for j,x in enumerate(s) for y in s[j+1:])
    displacements=sorted((v-j for j,v in enumerate(s)),reverse=True)
    return b*(n-b)+inv-2*sum(displacements[:b])


def conditional(n, fixed):
    return (n*n-fixed*fixed)//4


def four_cycle_bound(n, fixed):
    if n<12 or not 0<=fixed<=n:
        raise ValueError("Expected at least twelve sites and a valid fixed-site count.")
    b=n//2
    return (conditional(n,fixed)+band_budget(b)+band_budget(n-b))//3


def check(p):
    n=len(p)
    fixed=sum(i==v for i,v in enumerate(p))
    for b in {n//2,n-n//2}:
        a=n-b
        first=sum(p[i]==i for i in range(b));last=fixed-first
        area=two_part(p,b)
        assert 2*(a*b-area)>=first**2+last**2-(a-b)**2
        assert area<=conditional(n,fixed)


def verify():
    for n in range(2,10):
        for p in permutations(range(n)):
            check(p)
    rng=Random(143902)
    for _ in range(1000):
        n=rng.randint(12,120);p=list(range(n))
        s=sorted(rng.sample(range(n),rng.randint(0,n)))
        v=rng.sample(s,len(s))
        for i,j in zip(s,v):
            p[i]=j
        check(p)
    total=0
    for n in range(2,27,2):
        h=n//2
        for mask in range(1<<h):
            p=[i if mask&(1<<(i%h)) else (i+h)%n for i in range(n)]
            f=2*mask.bit_count()
            assert sum(outgoing_counts(minimum_lift(p)))==conditional(n,f)
            total+=1
    print(f"Checked both central charts on all permutations through nine sites and {total} partial half-turns.")
    print(f"Four-cycle upper bound at n=100, f=31 is {four_cycle_bound(100,31)}.")


if __name__=="__main__":
    verify()
