"""Check edit distance to a clockwise noncrossing permutation and two separated phases."""
from itertools import permutations
from random import Random

from verify_twentyone_noncrossing_rotations import block_geometry


def closest(p):
    """Return minimum Hamming distance and a realizing noncrossing label assignment."""
    n=len(p)
    m=2*n
    mate=[0]*m
    for i,y in enumerate(p):
        a,b=2*i,(2*y-1)%m
        mate[a],mate[b]=b,a
    score=[[0]*(m+1) for _ in range(m+1)]
    for i in range(m-1,-1,-1):
        k=mate[i]
        for j in range(i+1,m+1):
            score[i][j]=score[i+1][j]
            if i<k<j:
                score[i][j]=max(score[i][j],1+score[i+1][k]+score[k+1][j])
    selected={}
    pending=[(0,m)]
    while pending:
        i,j=pending.pop()
        if i>=j:
            continue
        k=mate[i]
        if i<k<j and score[i][j]==1+score[i+1][k]+score[k+1][j]:
            selected[i]=k
            selected[k]=i
            pending.extend(((i+1,k),(k+1,j)))
        else:
            pending.append((i+1,j))
    q=[-1]*n
    def add(a,b):
        if a%2:
            a,b=b,a
        assert a%2==0 and b%2==1
        q[a//2]=((b+1)//2)%n
    pending=[(0,m)]
    while pending:
        i,j=pending.pop()
        loose=[]
        while i<j:
            if i not in selected:
                loose.append(i)
                i+=1
                continue
            k=selected[i]
            assert i<k<j
            add(i,k)
            pending.append((i+1,k))
            i=k+1
        assert len(loose)%2==0
        for k in range(0,len(loose),2):
            add(loose[k],loose[k+1])
    assert sorted(q)==list(range(n)) and sum(a==b for a,b in zip(p,q))==score[0][m]
    return n-score[0][m],tuple(q)


def circle(x,n):
    return min(x%n,-x%n)


def check_intervals(p,first,second):
    n=len(p)
    h=n//2
    a=sum(x!=y for x,y in zip(p,first))
    b=sum((x+h)%n!=y for x,y in zip(p,second))
    d=a+b
    good=[i for i,y in enumerate(p) if y==first[i] and (y+h)%n==second[i]]
    intervals=[]
    for i in good:
        target={(i-j)%n for j in range(h)}
        image={p[(p[i]+j)%n] for j in range(h)}
        assert len(target^image)<=d
        intervals.append((i,p[i]))
    assert all(abs(circle(i-j,n)-circle(x-y,n))<=d for i,x in intervals for j,y in intervals)
    if n>=64*(d+1):
        error=min(max(circle(p[i]+i-c,n) for i in good) for c in range(n))
        assert error<=4*d
        for shift in (0,1,h,n-1):
            actual=min(sum((p[(i+j)%n]+shift-i)%n>=h for j in range(h)) for i in range(n))
            assert actual<=9*d+1


def controls():
    total=0
    for n in range(3,9):
        forward=[]
        for p in permutations(range(n)):
            cycles,cross=block_geometry(p)
            if not cross and all(c==sorted(c) for c in cycles):
                forward.append(p)
        known={}
        members=set(forward)
        def best(p):
            if p not in known:
                d,q=closest(p)
                assert q in members
                assert d==min(sum(a!=b for a,b in zip(p,v)) for v in forward)
                known[p]=q
            return known[p]
        for index,p in enumerate(permutations(range(n))):
            if n==8 and index%67:
                continue
            shifted=tuple((y+n//2)%n for y in p)
            check_intervals(p,best(p),best(shifted))
            total+=1
    rng=Random(74581)
    large=0
    for n in (128,257,448,779):
        for changed in (0,2,3):
            c=rng.randrange(n)
            first=[(c-i)%n for i in range(n)]
            p=first.copy()
            sites=rng.sample(range(n),changed)
            for i,j in zip(sites,sites[1:]):
                p[i],p[j]=p[j],p[i]
            second=[(y+n//2)%n for y in first]
            check_intervals(p,first,second)
            large+=1
    for d in range(10000):
        n=118*d+284
        assert n>=64*(d+1) and 9*d+1<=n//2-12 and 59*(9*d+1)+1214<=9*(n//2)
    print('Labeled nearest-partition and interval checks',total,'larger labeled cases',large,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    controls()
