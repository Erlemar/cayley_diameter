"""Count physical labeled boards in the two lowest prescribed travel layers."""
from itertools import combinations
from math import comb

from verify_tight_ring_one_surplus import component


def absolute_count(n):
    extra = minimum = 0
    for m in range(3,(n-3)//2+1):
        k = n-m
        assert (n*comb(k-1,m-1)) % m == 0
        minimum += 2*n*comb(k-1,m-1)//m
        extra += 2*n*comb(k,m-1)
    return minimum,extra


def compositions(total,count):
    for cuts in combinations(range(1,total),count-1):
        edges=(0,*cuts,total)
        yield tuple(b-a for a,b in zip(edges,edges[1:]))


def materialize(parts,m):
    values=[]
    for k,j in parts:
        start=len(values)
        values.extend(start+x for x in component(k,j))
    n=len(values)
    return tuple((x+m)%n for x in values)


def images(p):
    n=len(p)
    inverse=[0]*n
    for i,x in enumerate(p):inverse[x]=i
    for v in (p,inverse):
        for s in range(n):
            yield tuple((v[(j-s)%n]+s)%n for j in range(n))


def run():
    for n in range(9,17):
        minimum=set()
        extra=set()
        for m in range(3,(n-3)//2+1):
            k=n-m
            ordinary=set()
            special=set()
            for widths in compositions(k,m):
                ordinary.update(images(materialize([(w,0) for w in widths],m)))
            for widths in compositions(k,m-1):
                for j in range(1,widths[0]+1):
                    parts=[(widths[0],j),*((w,0) for w in widths[1:])]
                    special.update(images(materialize(parts,m)))
            for boards,t,union in ((ordinary,0,minimum),(special,1,extra)):
                assert not boards & union
                for p in boards:
                    h=[(x-i)%n for i,x in enumerate(p)]
                    majority=max(set(h),key=h.count)
                    assert majority in (m-1,n-m+1) and h.count(majority)==k-t
                    inversions=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
                    assert (inversions-(m*(n-1)+k+t))%2==0
                union.update(boards)
        assert not minimum & extra and (len(minimum),len(extra))==absolute_count(n)
    assert absolute_count(21)==(48488,456540)
    assert absolute_count(100)==(1584141679696744491348,70844969635852378820200)
    print('Exact two-orientation board counts at 21 and 100 sites',absolute_count(21),absolute_count(100))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    run()
