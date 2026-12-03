"""Verify the crossing bound and interval rigidity used to localize exceptional phases."""
from fractions import Fraction
from itertools import permutations
from math import isqrt
from random import Random

from verify_fixed_label_bound import q_value
from verify_noncrossing_stability import circle


def chord_data(p):
    n=len(p)
    mate=[0]*(2*n)
    for i,y in enumerate(p):
        b,w=2*i,(2*y-1)%(2*n)
        mate[b],mate[w]=w,b
    crossing=[]
    degree=[0]*n
    same=0
    for i in range(n):
        a=2*i
        b=mate[a]
        for j in range(i):
            c=2*j
            d=mate[c]
            if (min(a,b)<c<max(a,b)) == (min(a,b)<d<max(a,b)):
                continue
            crossing.append((i,j))
            degree[i]+=1
            degree[j]+=1
            same+=(a<b)==(c<d)
    stack=[]
    swaps=0
    for a,b in enumerate(mate):
        if a<b:
            stack.append(a)
            continue
        j=stack.index(b)
        assert (len(stack)-1-j)%2==0
        for k in range(j,len(stack)-1,2):
            assert stack[k]%2==stack[k+2]%2!=stack[k+1]%2
            stack[k],stack[k+2]=stack[k+2],stack[k]
            swaps+=3
        assert stack.pop()==b
    assert not stack and swaps==3*same and len(crossing)<=swaps
    return crossing,degree,same


def check_uncross(p,crossing,g,all_pairs):
    n=len(p)
    q=q_value(p)
    prev=q_value([(y-1)%n for y in p])
    unit=False
    for i,j in crossing:
        a=(j-i)%n
        b=(p[i]-i-1)%n+1
        c=(p[j]-i-1)%n+1
        if not a<b<c:
            i,j=j,i
            a=(j-i)%n
            b=(p[i]-i-1)%n+1
            c=(p[j]-i-1)%n+1
        assert 0<a<b<c<=n
        inside=sum(b<(p[(i+k)%n]-i-1)%n+1<c for k in range(1,a))
        unit|=inside==0
        if all_pairs:
            new=list(p)
            new[i],new[j]=new[j],new[i]
            assert q-q_value(new)==prev-q_value([(y-1)%n for y in new])==1+2*inside
    assert unit==(g>0)


def check_arcs(p,s,first,second,full=True):
    n=len(p)
    e=[a+b for a,b in zip(first,second)]
    for i,y in enumerate(p):
        left={p[(y+j)%n] for j in range(s)}
        right={(i-j)%n for j in range(s)}
        assert len(left^right)<=e[i]
    if full:
        length=min(s,n-s)
        for i,y in enumerate(p):
            for j,x in enumerate(p[:i]):
                assert 2*abs(min(circle(i-j,n),length)-min(circle(y-x,n),length))<=e[i]+e[j]
    if s==n//2:
        clean=[i for i in range(n) if e[i]==0]
        if len(clean)>=3:
            assert any(all((p[i]-sign*i)%n==(p[clean[0]]-sign*clean[0])%n
                           for i in clean) for sign in (-1,1))


def controls():
    total=uncross=pairs=0
    for n in range(3,9):
        for index,p in enumerate(permutations(range(n))):
            crossing,degree,g=chord_data(p)
            q=q_value(p)
            assert g==q-sum(y>i for i,y in enumerate(p))
            assert q+q_value([(y-1)%n for y in p])==n-1+2*g
            assert sum(degree)==2*len(crossing) and all(v%2==0 for v in degree)
            for i,y in enumerate(p):
                a={(i+j)%n for j in range(1,(y-i-1)%n+1)}
                assert len(a^{p[j] for j in a})==degree[i]
            literal=n<=6 or index%73==0
            check_uncross(p,crossing,g,literal)
            uncross+=len(crossing) if literal else 0
            if n<=6 or index%61==0:
                for s in range(1,n):
                    _,other,_=chord_data([(y+s)%n for y in p])
                    check_arcs(p,s,degree,other)
                    pairs+=1
            total+=1
    print('Labeled graphs',total,'literal uncrossings',uncross,'phase comparisons',pairs,flush=True)


def tail():
    # Below 4096 the diameter of the phase circle itself is below 345 sqrt(n).
    n=4096
    assert 80*(1+isqrt(18*n+288)+1)<345*isqrt(n)
    # For n >= 4096 divide by sqrt(n) and use its least possible value, 64.
    # Bound ceil(sqrt((16n+204)/9))+1 by sqrt((16n+204)/9)+2.
    assert Fraction(426,100)**2>18+Fraction(288,n)
    assert Fraction(134,100)**2>Fraction(16,9)+Fraction(204,9*n)
    assert 80*(Fraction(1,64)+Fraction(426,100))+2*Fraction(134,100)+Fraction(4,64)<345
    assert Fraction(53,800)*n+1<n//2-12
    assert 59*(Fraction(53,800)*n+1)+1214<=9*(n-1)/2
    assert 59*Fraction(53,800)<Fraction(9,2)
    rng=Random(10831)
    for n in (41,80,127,216):
        p=list(range(n))
        rng.shuffle(p)
        _,first,_=chord_data(p)
        for s in (1,n//4,n//2,n-2):
            _,second,_=chord_data([(y+s)%n for y in p])
            check_arcs(p,s,first,second)
    print('Universal phase separation at most 345 sqrt(n). One arc for n >',9*345**2,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions to check the inequalities.')
    controls()
    tail()
