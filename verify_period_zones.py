"""Check actual nonperiodic concatenations of the period-four local certificates."""
from bisect import bisect_left
from collections import Counter, deque
from itertools import permutations

from verify_period_four import read_plans, slope
from verify_stable_rate import ordered_band_bound as H


def boundary(d, phase):
    """The finite change in the images of all strictly negative source positions."""
    D=max(map(abs,d))
    images={i+d[(i+phase)%4] for i in range(-2*D,0)}
    return tuple(i for i in range(-D,D) if (i in images)!=(i<0))


def insertion_sum(places,n):
    tree=[0]*(n+1)
    total=0
    for pos in places:
        i=pos
        while i:
            total-=tree[i]
            i-=i&-i
        total+=pos
        i=pos+1
        while i<=n:
            tree[i]+=1
            i+=i&-i
    return total


def check(zones,b,plans):
    """Build both complete bands, including quota edits, and price every piece."""
    signature={boundary(d,r) for d,r,_ in zones}
    assert len(signature)==1
    D=max(abs(x) for d,_,_ in zones for x in d)
    ds=[]
    raw=[]
    intervals=[]
    for d,r,count in zones:
        mask,*bands,_,_=plans[d]
        P=len(mask)
        length=count*P
        start=len(ds)
        ds.extend(d[(i+r)%4] for i in range(length))
        raw.extend(int(mask[(i+r)%P]) for i in range(length))
        intervals.append((start,start+length,r,P,bands))
    n=len(ds)
    assert sum(raw)*2==n and n>2*D
    target=[(j+v)%n for j,v in enumerate(ds)]
    inverse=[-1]*n
    for i,v in enumerate(target):
        assert inverse[v]==-1
        inverse[v]=i
    winding=sum(ds)//n
    length=sum(i+ds[i]>j+ds[j%n] for i in range(n) for j in range(i+1,i+2*D))
    q=sum(abs(x) for x in ds)-length-winding**2
    assert q==sum((z-a)//4*slope(d) for (d,_,_),(a,z,*_) in zip(zones,intervals))-winding**2
    selected=raw.copy()
    for i,v in enumerate(ds):
        if target[i]!=i+v:
            selected[i]=int(target[i]>i)
    change=b-sum(selected)
    stop=0
    if change:
        for i in range(D,n-D):
            if bool(selected[i])!=(change>0):
                selected[i]=int(change>0)
                change+=-1 if change>0 else 1
                if not change:
                    stop=i+1
                    break
        assert change==0
    batches=0
    total=0
    for side in (0,1):
        coords=([i for i in range(n) if selected[inverse[i]]] if not side else
                [i for i in range(n) if not selected[i]])
        marks=[(target if side else inverse)[i] for i in coords]
        assert len(marks)==(n-b if side else b)
        total+=insertion_sum(marks,n)
        previous=0
        for a,z,r,P,bands in intervals:
            phase,k,e=bands[3*side:3*side+3]
            left=max(stop+2*D,a+2*D)
            start=left+(a-r+phase-left)%P
            count=max(0,(z-2*D-start)//(2*k))
            if not count:
                continue
            i=bisect_left(coords,start)
            j=bisect_left(coords,start+count*2*k)
            assert j-i==count*k and i>=previous
            total+=H(i-previous)+count*e
            previous=j
            batches+=count
        total+=H(len(coords)-previous)
    return n,b,q,batches,total


def local_radius():
    identity=tuple(range(6))
    distances={identity:0}
    pending=deque([identity])
    while pending:
        p=pending.popleft()
        for i in range(3):
            for r in (1,3):
                child=p[:i]+p[i+r:i+4]+p[i:i+r]+p[i+4:]
                if child not in distances:
                    distances[child]=distances[p]+1
                    pending.append(child)
    assert len(distances)==720
    return Counter(distances[p+(4,5)] for p in permutations(range(4)))


if __name__=='__main__':
    plans=read_plans()
    patterns=[((-2,0,2,0),2),((-3,1,2,0),1),((-3,3,0,0),1)]
    print('Four-site local length counts:',sorted(local_radius().items()))
    for rounds in ((27,32,29),(81,42,61,39),(31,37,41,43,47)):
        zones=[(*patterns[i%len(patterns)],2*r) for i,r in enumerate(rounds)]
        n=sum(len(plans[d][0])*r for d,_,r in zones)
        for x in (0,1,-4,n//6):
            values=check(zones,n//2+x,plans)
            assert values[-1]<=3*((n*n//4+4)//3)
            print('Size, width, defect, complete batches, three times length bound:',*values)
