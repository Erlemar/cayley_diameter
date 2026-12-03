"""Verify wrap counts for general minimum lifts and the resulting zero-seam bounds."""
from itertools import product
from random import Random
from wrapped4_general import minimum_lift, outgoing_counts


def check_lift(w,positive):
    n=len(w);p=sum(positive);q=n-p
    if not p or not q:return False
    delta=[j-i for i,j in enumerate(w)]
    travel=sum(d for d,flag in zip(delta,positive) if flag)
    length=sum(outgoing_counts(w));K=length-travel;h=p*q-travel
    A=sum(max(0,d-q) for flag,d in zip(positive,delta) if flag)
    C=sum(max(0,-p-d) for flag,d in zip(positive,delta) if not flag)
    g=A+C;t=min(A,C)
    assert 0<=g<=K and h>=0
    wrong=right=left=allowed=free=0
    for seam in range(n):
        lo=hi=bad=0
        for i,(flag,d) in enumerate(zip(positive,delta)):
            end=(i-seam)%n+d+(-q if flag else p)
            if end<0:
                if flag:lo+=1
                else:bad+=1
            if end>=n:
                if flag:bad+=1
                else:hi+=1
        left+=lo;right+=hi;wrong+=bad
        if not bad:
            allowed+=1
            assert lo==hi
            free+=lo==0
    assert (left,right,wrong)==(h+A,h+C,g)
    assert allowed>=n-g and free>=n-g-h-t
    if g<n and n>=28+g:
        j=(h+t)//(n-g)
        if j:
            assert 28*j-h<=28-n+g+t
            if h>=n and n>=28+2*g+t:assert 28*j-h<=28-n
        else:assert free>0
    return K>0


def numerical():
    # At fixed n,g,t the largest value of 28j-h for a given positive
    # quotient j occurs at the least admissible h in that quotient.
    cases=0
    for n,g in product(range(28,251),range(66)):
        if n<28+g:continue
        for t in {0,g//3,g//2}:
            for j in (1,2,3,10):
                h=j*(n-g)-t
                assert (h+t)//(n-g)==j and 28*j-h<=28-n+g+t
                h=max(h,n)
                if n>=28+2*g+t and (h+t)//(n-g)==j:assert 28*j-h<=28-n
                cases+=1
    assert 1000>=152+99*10/2
    assert (1000-65-3*25-3*14*10+2)//3==147
    # The example is an odd physical transposition inside the positive class.
    for m in range(8,77,3):
        n=2*m;w=[i+(m-2 if i%2 else 2-m) for i in range(n)]
        w[1],w[3]=w[3],w[1]
        positive=[bool(i%2) for i in range(n)]
        assert max(v-i for i,v in enumerate(w))-min(v-i for i,v in enumerate(w))<n
        assert sum(outgoing_counts(w))==m*m-n+1 and check_lift(w,positive)
    print('Checked',cases,'quotient endpoints and a family with a genuine same-class inversion.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    rng=Random(281141);mixed=0;count=0
    for n in range(6,52):
        for _ in range(13):
            p=list(range(n));rng.shuffle(p);w=minimum_lift(p)
            positive=[v>i or (v==i and rng.choice((False,True))) for i,v in enumerate(w)]
            mixed+=check_lift(w,positive);count+=1
    assert mixed>500
    print('Verified seam traffic on',count,'minimum lifts, including',mixed,'with same-class inversions.')
    numerical()
