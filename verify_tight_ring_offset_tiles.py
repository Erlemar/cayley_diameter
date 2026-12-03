"""Joined physical charts with one exceptional quota and constant free-cut residues."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

from verify_tight_ring_ordered_tiles import (capacity,cost,direct_sum,get_profiles,
    load_charts,outstanding,population_tables,read_chart_file,residue_support,shapes)


def component(q,k,t):
    """Enumerate indecomposable ordered shuffles by their positive crossing counts."""
    n=q+k
    extra=t-q+1
    if min(q,k)<1 or extra<0:
        return
    sites=set(range(n))
    for added in combinations_with_replacement(range(2,n-1),extra):
        height=[0]+[1]*(n-1)+[0]
        for i in added:
            height[i]+=1
        if any(abs(a-b)>1 for a,b in zip(height,height[1:])):
            continue
        up=[i for i in range(n) if height[i+1]>height[i]]
        down=[i for i in range(n) if height[i+1]<height[i]]
        level=[i for i in range(n) if height[i+1]==height[i]]
        if len(up)>q:
            continue
        for stable in combinations(level,q-len(up)):
            source=sorted(up+list(stable))
            targets=sorted(down+list(stable))
            v=[0]*n
            for i,j in zip(source,targets):
                v[i]=j
            for i,j in zip(sorted(sites.difference(source)),sorted(sites.difference(targets))):
                v[i]=j
            yield tuple(v)


def components():
    parts={}
    for t in range(5):
        for q in range(1,t+2):
            for z in range(14):
                k=q+z-t
                if k<1 or (k-q)%3:
                    continue
                block=list(component(q,k,t))
                if q+k<=13:
                    independent={v for v in shapes(q,t,z) if
                                 all(max(v[:j])>=j for j in range(1,len(v)))}
                    assert len(block)==len(independent) and set(block)==independent
                if block:
                    parts[q,t,z]=block
    assert len(parts)==46 and sum(map(len,parts.values()))==7149
    return parts


def equal_residue_tables(charts):
    parts=components()
    @cache
    def layouts(q,t,z):
        if not q:
            return [()] if t==z==0 else []
        result=[]
        for (k,x,y),values in parts.items():
            if k<=q and x<=t and y<=z:
                result.extend(direct_sum((v,w)) for v,w in product(values,layouts(q-k,t-x,z-y)))
        return result
    @cache
    def count(q,t,z):
        if not q:
            return int(t==z==0)
        return sum(len(v)*count(q-k,t-x,z-y) for (k,x,y),v in parts.items()
                   if k<=q and x<=t and y<=z)
    assert count(29,4,13)==2_413_462_400
    bounds={}
    number=Counter()
    for q in (3,5,6):
        for t in range(4 if q==3 else 5):
            for z in range(13 if q==3 else 14):
                words=layouts(q,t,z)
                assert len(words)==count(q,t,z)
                if words:
                    k=q+z-t
                    bounds[q,t,z]=max(3*cost(charts[q,v])-q*k for v in words)
                number[q]+=len(words)
    assert number[5]==28631 and number[6]==94045
    return bounds,number


def add_bounds(pieces,t,z):
    table={(0,0):0}
    for piece in pieces:
        nxt={}
        for (used,weight),price in table.items():
            for (r,y),extra in piece.items():
                key=used+r,weight+y
                if key[0]<=t and key[1]<=z:
                    nxt[key]=max(nxt.get(key,-10000),price+extra)
        table=nxt
    return table[t,z]


def population_filter(table,n):
    result=set()
    for a in range(15,n-10):
        b=n-a
        if b>2*a or 22*min(a,b)>17*max(a,b):
            continue
        for h,bad in outstanding(table,n,a):
            if n-h<=len(bad)*capacity(a,b) and residue_support(a,b,bad)&(1<<(h-a)):
                result.add((a,b,h,tuple(sorted(bad))))
    return result


def verify():
    charts=load_charts()
    extra=read_chart_file(Path(__file__).with_name('tight_ring_offset_tiles.txt.gz'))
    for key,ch in extra.items():
        assert key not in charts or cost(ch)<cost(charts[key])
        charts[key]=ch
    triples,pairs=population_tables(charts)
    unrestricted={3:{k:3*v for k,v in triples.items()},6:{k:3*v for k,v in pairs.items()}}
    mono,pop=equal_residue_tables(charts)
    def regular(q,z):
        k=q+z
        return max(3*cost(charts[q,v])-q*k for v in shapes(q,0,z))
    result={}
    for m,K,q,ts in ((26,35,5,range(3)),(28,37,4,(1,)),(29,38,5,range(3))):
        for t in ts:
            z=K-m+t
            regular_tail={(0,y):regular(q,y)+2*((q*(K-q-y))%3) for y in range(z+1)}
            pieces=[unrestricted[6]]*((m-q)//6)+[regular_tail]
            if (m-q)%6:
                pieces.append(unrestricted[3])
            total=m*K+add_bounds(pieces,t,z)
            assert total%3==0
            result[m,K,t]=total//3
    for t in range(3):
        # Select a phase avoiding the unavailable cuts. Among nine triples
        # there is a regular one, which can be chosen as the singleton.
        single={(0,y):unrestricted[3][0,y] for y in range(9+t)}
        length=27*35+add_bounds([unrestricted[6]]*4+[single],t,8+t)
        assert not length%3
        result[27,35,t]=length//3
    for m,K,t,quotas in ((26,35,3,(6,6,6,3,5)),(29,38,4,(6,6,6,6,5))):
        pieces=[{(r,y):v for (q,r,y),v in mono.items() if q==size} for size in quotas]
        total=m*K+add_bounds(pieces,t,K-m+t)
        assert total%3==0
        result[m,K,t]=total//3
    p=get_profiles()
    for n in (61,62,65,67):
        for a,b,h,bad in population_filter(p,n):
            m,K=sorted((a,b))
            if n==62 and h-K==4:
                continue
            if h-K>2:
                assert len(bad)==1 and (K-m)%3==0 and m%3
            assert result[m,K,h-K]<=(n*n//4+4)//3
    print('Labeled sorting ceilings',sorted(result.items()),flush=True)
    assert result=={(26,35,0):309,(26,35,1):310,(26,35,2):311,(26,35,3):310,
                    (27,35,0):320,(27,35,1):319,(27,35,2):320,
                    (28,37,1):352,(29,38,0):374,(29,38,1):373,(29,38,2):374,
                    (29,38,4):374}
    print('Additional physical charts',len(extra),'turns',sum(map(cost,extra.values())))
    print('Constant-residue local layouts',dict(sorted(pop.items())))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
