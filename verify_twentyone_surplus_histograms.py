"""Displacement multisets admitted by a low-surplus strict lift at some 21-site phase."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import permutations

LAYERS=((165,165,6720,42,0),(209,209,8757,294,84),(502,491,20433,1470,1050),
        (947,923,38577,5460,4452),(1873,1804,75411,16590,15540),
        (3254,3120,130704,42504,40698),(6069,5721,239631,99120,96264))


@cache
def partitions(total, length, smallest=1):
    if length==0:
        return ((),) if total==0 else ()
    return tuple((k,)+tail for k in range(smallest,total//length+1)
                 for tail in partitions(total-k,length-1,k))


def orbit(h):
    rev = (h[0],)+h[:0:-1]
    return {v[i:]+v[:i] for v in (h,rev) for i in range(len(v))}


def layer(n, extra):
    result = set()
    for m in range(1,n//2+1):
        k=n-m
        travel=k+extra
        for left in partitions(travel,k):
            negatives=Counter((-i)%n for i in left)
            for right in partitions(travel,m):
                histogram=negatives+Counter(i%n for i in right)
                h=tuple(histogram[x] for x in range(n))
                result.add(min(orbit(h)))
    return result


def control():
    # Hall's realization theorem can be checked literally for these smaller cyclic groups.
    for n in range(3,9):
        actual={tuple(Counter((v[i]-i)%n for i in range(n))[j] for j in range(n))
                for v in permutations(range(n))}
        for extra in range(4):
            assert all(orbit(h)<=actual for h in layer(n,extra))


def minimum_surplus(histogram):
    n=len(histogram);best=n*n
    for h in orbit(histogram):
        z=h[0]
        prefix=[0]
        for a in range(1,n):
            for _ in range(h[a]):prefix.append(prefix[-1]+a)
        S=prefix[-1]
        assert S%n==0
        for m in range(1,n//2+1):
            k=n-m
            j=min(min(m,z),max(0,m+z-n,k-S//n))
            val=prefix[m-j]+max(n*j,n*k-S)-k
            best=min(best,val)
    return best


def run(last):
    covered=set()
    for extra in range(last+1):
        histograms=layer(21,extra)
        new=histograms-covered
        absolute=sum(len(orbit(h)) for h in new)
        support_failure=sum(len(orbit(h)) for h in new if max(h)<12)
        many_diagonals=sum(len(orbit(h)) for h in new if max(h)<12 and sum(v>0 for v in h)>4)
        assert all(minimum_surplus(h)==extra for h in new)
        if extra<len(LAYERS):assert (len(histograms),len(new),absolute,support_failure,many_diagonals)==LAYERS[extra]
        print(extra,len(histograms),len(new),absolute,support_failure,many_diagonals,flush=True)
        covered|=histograms
    print('All histogram orbits',len(covered),'absolute histograms',sum(len(orbit(h)) for h in covered),flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--last',type=int,default=6)
    args=p.parse_args()
    control()
    run(args.last)
