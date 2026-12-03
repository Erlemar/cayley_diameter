"""Verify right-growing certificates for the relative-defect-four offset profile."""
import gzip
from functools import cache
from itertools import product
from pathlib import Path

from verify_growth_bound import ordinals, signature
from wrapped4_growth import supported_gaps


@cache
def origin_changes(t):
    """Normalize a changed-site order at the same physical rotation width."""
    m = len(t)
    reflected_inverse = tuple(-t.index(-i % m) % m for i in range(m))
    candidates = [(tuple((v[(i+j)%m]-j)%m for i in range(m)),rev,j)
                  for v,rev in ((t,False),(reflected_inverse,True)) for j in range(m)]
    least = min(u for u,_,_ in candidates)
    return least,[(rev,j) for u,rev,j in candidates if u==least]


def key(t,g):
    u,origins = origin_changes(t)
    choices = []
    for reverse,j in origins:
        v = g[::-1] if reverse else g
        choices.append(v[j:]+v[:j])
    return u,min(choices)


def minimum_layouts(r,n):
    """Retain precisely the number of gap triples needed on the seed circle."""
    m = len(r)
    def distribute(i,left,prefix):
        if i+1==m:
            yield prefix+(r[i]+3*left,)
        else:
            for j in range(left+1):
                yield from distribute(i+1,left-j,prefix+(r[i]+3*j,))
    yield from distribute(0,(n-m-sum(r))//3,())


def required(b):
    rows = set()
    for m in range(2,9):
        if (b>=6 and m<=4) or (b>=7 and m<=5):
            continue
        for t,q in ordinals(m):
            if q>4 or origin_changes(t)[0]!=t:
                continue
            for r in product(range(3),repeat=m):
                if key(t,r)!=(t,r):
                    continue
                h = m+sum(r)
                s = 2*b+(0,1,-1)[(h-2*b)%3]
                # At widths seven or more the earlier central proof is used only
                # for s>=13. At five and six its first two seed sizes also help.
                central = s>=13 or (b<=6 and s>=11 and m<8)
                if central and s>=h:
                    continue
                n = h
                while n<max(2*b,11):
                    n += 3
                for g in minimum_layouts(r,n):
                    u,gg = key(t,g)
                    rows.add((n,u,gg))
    return rows


def check():
    seen = {b:set() for b in range(5,12)}
    with gzip.open(Path(__file__).with_name('defect_profile_words.txt.gz'),'rt') as stream:
        for row in stream:
            size,width,relative,*letters = row.split()
            n,b = int(size),int(width)
            perm = tuple(int(x,36) for x in relative)
            assert sorted(perm)==list(range(n))
            t,g = signature(perm)
            assert key(t,g)==(t,g) and (n,t,g) not in seen[b]
            source = [(v+b)%n for v in perm]
            state = list(source)
            moves = list(map(int,letters))
            assert len(moves)<=(b*(n-b)+4)//3
            for z in moves:
                assert 1<=abs(z)<=n
                sites = [(abs(z)-1+j)%n for j in range(4)]
                old = [state[i] for i in sites]
                for i,value in zip(sites,old[1:]+old[:1] if z>0 else old[-1:]+old[:-1]):
                    state[i] = value
            assert state==list(range(n))
            assert all(right for right,_ in supported_gaps(source,b,moves))
            seen[b].add((n,t,g))
    for b,actual in seen.items():
        assert actual==required(b), (b,len(actual),len(required(b)))
    print('Verified physical words and right cuts at widths 5 through 11:',
          [len(v) for v in seen.values()], 'total',sum(map(len,seen.values())))


if __name__=='__main__':
    check()
