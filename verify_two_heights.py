"""Sharp wrapped four-cycle bound with two distinct three-divisible positive heights."""
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random
import gzip

from verify_small_support_geodesics import deficit, shape, transforms
from wrapped4_bridge import source_from_code
from wrapped4_growth import supported_gaps
from wrapped4_single_site import turn


@cache
def canonical(p):
    return min(t for t,*_ in transforms(p,tuple(range(len(p))),1,2))


def cyclically_increasing(values):
    return len(values)<2 or sum(a>b for a,b in zip(values,values[1:]+values[:1]))==1


@cache
def ordinals():
    found = set()
    for s in (6,7):
        for p in permutations(range(s)):
            if any(i==v for i,v in enumerate(p)) or deficit(p)!=6:
                continue
            distances = tuple((v-i)%s for i,v in enumerate(p))
            t = sum(distances)//s
            for e in range(1,6//t+1):
                m = e+t
                if m>s:
                    continue
                for mid in combinations(range(s),m):
                    low = [i for i in range(s) if i not in mid]
                    if sum(distances[i] for i in low)!=6-e*t:
                        continue
                    if all(cyclically_increasing([p[i] for i in group]) for group in (mid,low)):
                        found.add(canonical(p))
                        break
    assert sum(len(p)==6 for p in found)==5 and len(found)==16
    return tuple(sorted(found))


def two_level(code):
    """Recover all actual integer targets, before testing minimum range."""
    h,M = sorted(set(code)-{0})
    n = len(code)
    zs = [i for i,c in enumerate(code) if not c]
    us = [i for i,c in enumerate(code) if c<M]
    ranks = {v:i for i,v in enumerate(us)}
    z,u = len(zs),len(us)
    source = [i+M for i in range(n)]
    theta = []
    for i,c in enumerate(code):
        if c==M:
            continue
        if c:
            previous = ranks[i]
        else:
            index = zs.index(i)-h
            previous = ranks[zs[index%z]]+(index//z)*u
            theta.append(previous-(M-h)-ranks[i]+u)
        rank = previous-(M-h)
        source[i] = M+us[rank%u]+(rank//u)*n
    return source,theta


def check_rank_formula():
    rng = Random(247811)
    accepted = 0
    for _ in range(1800):
        n = rng.randrange(10,34)
        h,M = sorted(rng.sample(range(3,n,3),2))
        z = rng.randint(3,n-2)
        m = rng.randint(1,n-z-1)
        code = [0]*z+[h]*m+[M]*(n-z-m)
        rng.shuffle(code)
        w,theta = two_level(code)
        assert w==source_from_code(code)
        e,t = M-z,z+m-M
        q = M*(n-M)-sum(code)
        assert sum(theta)==q-e*t
        if e<=0:
            continue
        minimum = max(v-i for i,v in enumerate(w))-min(v-i for i,v in enumerate(w))<=n
        assert minimum==(min(theta)>=0 and M-h<=m+z)
        if not minimum:
            continue
        accepted += 1
        rel = [(v-M)%n for v in w]
        sites = [i for i,v in enumerate(rel) if i!=v]
        ranks = {v:j for j,v in enumerate(sites)}
        ds = [(ranks[rel[i]]-ranks[i])%len(sites) for i in sites]
        assert sum(ds)==t*len(sites) and len(sites)<=q+1
        assert [v for i,v in zip(sites,ds) if code[i]==0]==[v for v in theta if v]
        if q==6 and len(sites)>5:
            assert canonical(tuple(ranks[rel[i]] for i in sites)) in ordinals()
    assert accepted>30
    return accepted


def bank():
    store = defaultdict(set)
    valid = set(ordinals())
    count = 0
    with gzip.open(Path(__file__).with_name('two_height_words.txt.gz'),'rt') as records:
        for row in records:
            size,offset,symbols,length,*letters = row.split()
            n,b = int(size),int(offset)
            a = n-b
            rel = [int(v,36) for v in symbols]
            assert sorted(rel)==list(range(n))
            word = list(map(int,letters))
            assert len(word)==int(length) and len(word)<=(a*b+4)//3
            p = [(v+b)%n for v in rel]
            order,gaps = shape(p,b)
            assert order in valid
            assert all(right and left for right,left in supported_gaps(p,b,word))
            for mv in word:
                assert 1<=abs(mv)<=n
                turn(p,abs(mv)-1,4,1 if mv>0 else -1)
            assert p==list(range(n))
            for t,gg,x,y in transforms(order,gaps,a,b):
                if t==order:
                    store[t,tuple(g%3 for g in gg),x%3,y%3].add((gg,x,y))
            count += 1
    assert count>0
    return store,count


def verify():
    accepted = check_rank_formula()
    store,words = bank()
    targets = {(11,9),(10,12),(11,12),(12,12),(13,12)}
    checked = 0
    for a,b in sorted(targets|{(b,a) for a,b in targets}):
        n = a+b
        for s in (6,7):
            types = [t for t in ordinals() if len(t)==s]
            for more in combinations(range(1,n),s-1):
                slots = (0,*more,n)
                g = tuple(j-i-1 for i,j in zip(slots,slots[1:]))
                residues = tuple(v%3 for v in g)
                for t in types:
                    assert any(x<=a and y<=b and all(u<=v for u,v in zip(gg,g))
                               for gg,x,y in store[t,residues,a%3,b%3]),(a,b,t,g)
                    checked += 1
    assert checked==8680122
    print(f'Replayed {words} growth certificates and verified all {checked} rooted configurations. '
          f'Checked the rank formula on 1800 codes, including {accepted} minimum codes with z<M.')


if __name__=='__main__':
    verify()
