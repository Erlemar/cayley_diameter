"""Certify the proposed diameter for every five-site perturbation of a rotation."""
import gzip
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from random import Random

from verify_small_support_geodesics import deficit, grow_to, shape, transforms
from wrapped4_general import undo
from wrapped4_growth import supported_gaps
from wrapped4_layers import band_budget
from wrapped4_prescribed_turns import reflect
from wrapped4_single_site import turn


def key(t,g,a,b):
    return t,tuple(i%3 for i in g),a%3,b%3


def cap(n):
    return (n*n//4+4)//3


@cache
def banks():
    wide,edges,raw=defaultdict(set),set(),defaultdict(list)
    counts=Counter()
    with gzip.open(Path(__file__).with_name("five_site_certificates.txt.gz"),"rt") as fp:
        for line in fp:
            mode,size,offset,symbols,*tail=line.split()
            n,b=int(size),int(offset)
            a=n-b
            rel=[int(v,36) for v in symbols]
            assert sorted(rel)==list(range(n))
            p=[(v+b)%n for v in rel]
            t,g=shape(p,b)
            assert len(t)==5
            moves=tuple(map(int,tail))
            cut_extra=0 if mode=="B" else int(mode)
            cuts=supported_gaps(p,b,moves,cut_extra)
            assert all(r and (mode!="B" or l) for r,l in cuts)
            for m in moves:
                assert 1<=abs(m)<=n
                turn(p,abs(m)-1,4,1 if m>0 else -1)
            assert p==list(range(n))
            if mode=="B":
                assert len(moves)<=(a*b+4)//3
            else:
                parent=20+(n-20)%3
                assert 13<=n<=15 and 3<=b<=6 and 0<=cut_extra<=2
                assert len(moves)+(parent-n)//3*(b+2*cut_extra)<=cap(parent)
            for u,gg,x,y in transforms(t,g,a,b):
                if mode=="B":
                    wide[key(u,gg,x,y)].add((gg,x,y))
                elif y==b:
                    edges.add((u,gg,b))
            raw[key(t,g,a,b)].append(((g,a,b,rel,moves),mode,cut_extra))
            counts["two" if mode=="B" else "one"]+=1
    return wide,edges,raw,counts


def wider(t,g,a,b):
    return any(x<=a and y<=b and all(u<=v for u,v in zip(gg,g))
               for gg,x,y in banks()[0].get(key(t,g,a,b),()))


def grown_word(p,b):
    """Construct the certified word for five changed sites and widths at least three."""
    n=len(p)
    if sorted(p)!=list(range(n)) or not 0<=b<n or len(shape(p,b)[0])!=5:
        raise ValueError("Expected a permutation differing from its rotation at five sites.")
    if min(b,n-b)<3 or (min(b,n-b)<7 and n<20):
        raise ValueError("The growing certificate uses widths at least seven or a circle of at least twenty sites.")
    for inv,mirror in product((False,True),repeat=2):
        v=[p.index(i) for i in range(n)] if inv else list(p)
        if mirror:
            v=[-v[-i%n]%n for i in range(n)]
        y=(-b)%n if inv!=mirror else b
        t,g=shape(v,y)
        for h in range(5):
            u=tuple((t[(i+h)%5]-h)%5 for i in range(5))
            gg=g[h:]+g[:h]
            for seed,mode,extra in banks()[2].get(key(u,gg,n-y,y),()):
                small,x0,y0,_,moves=seed
                if x0>n-y or y0>y or any(l>r for l,r in zip(small,gg)):
                    continue
                if mode!="B" and (y!=y0 or len(moves)+(n-y-x0)//3*(y+2*extra)>cap(n)):
                    continue
                word=grow_to(v,y,gg,seed,extra)
                if mirror:
                    word=[reflect(z,n) for z in word]
                return undo(word) if inv else word
    raise AssertionError("No seed for the requested layout.")


def verify():
    ordinals=[t for t in permutations(range(5)) if all(i!=v for i,v in enumerate(t))]
    counts=Counter()
    for a,b in list(product(range(7,10),repeat=2))+[
            (n-b,b) for n in (13,14,15) for b in range(3,7)]:
        n=a+b
        for tail in combinations(range(1,n),4):
            sites=(0,)+tail
            g=tuple((sites[(i+1)%5]-s-1)%n for i,s in enumerate(sites))
            for t in ordinals:
                good=wider(t,g,a,b)
                if min(a,b)>=7:
                    assert good
                    counts["interior"]+=1
                else:
                    assert good or (t,g,b) in banks()[1]
                    counts["edge"]+=1
    # The small-offset estimate uses the average over all linear seams.
    for n in range(21,31):
        for b in range(3):
            area=b*(n-b)
            tail=(n*((5-b)**2//4))//5
            assert (area-3+2*tail+band_budget(n-b)+band_budget(b))//3<=cap(n)
    assert sorted(set(deficit(t) for t in ordinals))==[3,4,5,6]
    rng=Random(591021)
    for _ in range(500):
        n=rng.randint(20,62); b=rng.randint(3,n-3)
        sites=sorted(rng.sample(range(n),5));t=rng.choice(ordinals)
        p=[(i+b)%n for i in range(n)]
        for j,v in enumerate(t):
            p[sites[j]]=(sites[v]+b)%n
        w=grown_word(p,b)
        limit=(b*(n-b)+4)//3 if min(b,n-b)>=7 else cap(n)
        assert len(w)<=limit
        for letter in w:
            turn(p,abs(letter)-1,4,1 if letter>0 else -1)
        assert p==list(range(n))
    print(f"Seed words {dict(banks()[3])}. Rooted layouts {dict(counts)}. Replayed 500 enlargements.")


if __name__=="__main__":
    verify()
