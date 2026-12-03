"""Cyclic adjacent distances at all physical offsets and for involutions."""
from itertools import permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts


def distances(p):
    n=len(p)
    if n<2 or sorted(p)!=list(range(n)):
        raise ValueError("Expected a permutation on at least two sites.")
    w=minimum_lift(p)
    displacements=sorted((v-i for i,v in enumerate(w)),reverse=True)
    initial=sum(outgoing_counts(w))
    result=[initial]
    for b,d in enumerate(displacements[:-1]):
        result.append(result[-1]+n-2*b-1-2*d)
    return result


def chord_data(p):
    n=len(p)
    if sorted(p)!=list(range(n)) or any(p[v]!=i for i,v in enumerate(p)):
        raise ValueError("Expected an involution.")
    pairs=[(i,v) for i,v in enumerate(p) if i<v]
    crossings=sum(i<j<u<v for i,u in pairs for j,v in pairs)
    lengths=sorted(min(v-i,n-v+i) for i,v in pairs)
    return crossings,lengths


def involution_distances(p):
    n=len(p)
    crossings,lengths=chord_data(p)
    low=[0]
    for value in lengths:
        low.append(low[-1]+value)
    k=len(lengths)
    return [b*(n-b)-k-2*crossings+2*low[max(0,k-min(b,n-b))] for b in range(n)]


def threshold_partition(p):
    """Find invariant intervals for a noncrossing involution and merge small neighbors."""
    n=len(p)
    crossings,_=chord_data(p)
    if crossings:
        raise ValueError("The chords must have disjoint interiors.")
    occupied=set()
    for i,v in enumerate(p):
        if i<v:
            start,d=(i,v-i) if v-i<=n//2 else (v,n-v+i)
            occupied.update((start+j)%n for j in range(d))
    seam=next(j for j in range(n) if j not in occupied)
    origin=(seam+1)%n
    q=[(p[(i+origin)%n]-origin)%n for i in range(n)]
    lengths=[]
    i=0
    while i<n:
        last=q[i]
        assert i<=last<=i+n//2 and all(i<=v<=last for v in q[i:last+1])
        lengths.append(last+1-i)
        i=last+1
    while len(lengths)>3:
        j=next(j for j in range(len(lengths)) if lengths[j]+lengths[(j+1)%len(lengths)]<=n//2+1)
        if j==len(lengths)-1:
            origin=(origin-lengths[-1])%n
            lengths=[lengths[-1]+lengths[0]]+lengths[1:-1]
        else:
            lengths[j:j+2]=[lengths[j]+lengths[j+1]]
    return origin,lengths


def verify():
    count=0
    for n in range(2,9):
        for p in permutations(range(n)):
            w=minimum_lift(p)
            base=sum(outgoing_counts(w))
            q=sum(abs(v-i) for i,v in enumerate(p))-sum(x>y for i,x in enumerate(p) for y in p[i+1:])
            assert base==sum(abs(v-i) for i,v in enumerate(w))-q
            profile=distances(p)
            for b,d in enumerate(profile):
                assert sum(outgoing_counts(minimum_lift([(v+b)%n for v in p])))==d
            if all(p[j]==i for i,j in enumerate(p)):
                assert profile==involution_distances(p)
                if chord_data(p)[0]==0:
                    threshold_partition(p)
            count+=1
    rng=Random(807731)
    for _ in range(400):
        n=rng.randint(20,140)
        circle=list(range(n));p=list(circle)
        for _ in range(rng.randint(0,n//2)):
            i=rng.randrange(len(circle));j=(i+1)%len(circle)
            u,v=circle[i],circle[j];p[u],p[v]=v,u
            circle=[x for x in circle if x not in (u,v)]
        start,widths=threshold_partition(p)
        assert len(widths)<=3 and sum(widths)==n and max(widths)<=n//2+1
        for width in widths:
            assert all((p[(start+i)%n]-start)%n<width for i in range(width))
            start+=width
    print(f"Checked every rotation of {count} permutations and 400 enlarged interval partitions.")


if __name__=="__main__":
    verify()
