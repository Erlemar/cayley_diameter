"""Check the circular triple identity and the upper bound from one displacement histogram."""
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt

from verify_boundary_selection import allowance
from verify_fixed_label_bound import q_value
from verify_mixed_bisections import binary_cost, square_excess


def inversions(p):
    return sum(a>b for i,a in enumerate(p) for b in p[i+1:])


def direct_controls():
    boards=anchors=intervals=complete=0
    for n in range(3,9):
        h=n//2
        halves=[{(s+i)%n for i in range(h)} for s in range(n)]
        triples=list(combinations(range(n),3))
        for p in permutations(range(n)):
            boards+=1
            w=[-x%n for x in p]
            reversed_triples=sum((w[j]-w[i])%n>(w[k]-w[i])%n for i,j,k in triples)
            assert reversed_triples==n*inversions(w)-sum((w[i]-i)**2 for i in range(n))
            qs=[q_value([(x+t)%n for x in p]) for t in range(n)]
            assert 2*sum(qs)==n*(n-1)+2*reversed_triples
            e=n-len({(x-i)%n for i,x in enumerate(p)})
            assert sum(qs)-n*min(qs)<=e*(n*n//4)
            anchor_cost=[]
            for m in range(n):
                word=tuple((w[(m+i)%n]-w[m])%n for i in range(n))
                anchor_cost.append(inversions(word))
            assert sum(anchor_cost)==3*reversed_triples
            anchors+=n
            m=min(range(n),key=anchor_cost.__getitem__)
            c=(m-w[m])%n
            tau=[(c+x)%n for x in w]
            travel=sum(min((x-i)%n,(i-x)%n) for i,x in enumerate(tau))
            assert travel<=2*anchor_cost[m]
            choices=[]
            for half in halves:
                exits=len({tau[i] for i in half}-half)
                assert exits*exits+exits%2<=travel
                reflection_exits=len({(c-i)%n for i in half}-half)
                choices.append(reflection_exits)
                assert len({p[i] for i in half}-half)<=exits+reflection_exits
                intervals+=1
            assert min(choices)<=int(n%2==0)
            if e==0:
                assert n%2==1 and len(set(qs))==1
                assert (qs[0]==h)==all((w[i]-i)%n==w[0] for i in range(n))
                complete+=1
    print('Checked',boards,'labeled boards,',anchors,'anchors,',intervals,
          'balanced intervals and',complete,'complete displacement lists.',flush=True)


def maximum_half_costs(limit):
    part=[2*(allowance(t)+binary_cost(t))+square_excess(t) for t in range(limit+1)]
    maxima=[]
    for r in range(limit+1):
        local=6+r+max(part[l]+part[r-l] for l in range(r+1))
        maxima.append(max(local,maxima[-1]) if maxima else local)
    return maxima


def maximum_exits(n,e):
    top=n*n//4
    target=(top+4)//3
    extra=min(Fraction(16*n+204,9), Fraction(67*n+1046+13*(n%2),45))
    maximum_q=(top+extra-3*(target+1)).__floor__()
    twice_inversions=6*(maximum_q+Fraction(e*top,n)-Fraction(n-1,2))
    return 0 if twice_inversions<0 else isqrt(twice_inversions.__floor__())+int(n%2==0)


def cutoffs():
    # Above 20,000 the quadratic and the two linear inequalities in (836) are monotone.
    tail=20000
    assert tail*tail-9840*tail-238400>0 and 2*tail>9840
    assert 3*tail>=40*1214+180 and 3*tail+500<=20*tail
    worst=maximum_half_costs(1500)
    for one_diagonal in (True,False):
        last_failure=0
        for n in range(21,tail+1):
            if one_diagonal and n%2==0:continue
            e=0 if one_diagonal else n//300
            r=maximum_exits(n,e)
            h=n//2
            top=n*n//4
            target=(top+4)//3
            if r>3 and (r>h-12 or top-h+worst[r]>=3*(target+1)):
                last_failure=n
        expected=1441 if one_diagonal else 10520
        assert last_failure==expected
        print('Last size outside this sufficient test with',
              'no missing differences' if one_diagonal else 'at most floor(n/300) missing differences',
              last_failure,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions.')
    direct_controls()
    cutoffs()
