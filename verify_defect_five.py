"""Verify growing sorting words for the central relative-defect-five family."""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import gzip
import sys

from wrapped4_growth import supported_gaps
from wrapped4_paired_blocks import replay


def derangements(m):
    """Close and open arcs on the two sides, using exactly five units of defect."""
    pi=[-1]*m

    def generate(i,up,down,q):
        if q+len(up)>5 or len(up)>m-i:
            return
        if i==m:
            if q==5:
                yield tuple(pi)
            return
        yield from generate(i+1,up+(i,),down+(i,),q)
        for x,a in enumerate(reversed(up)):
            if q+1+x>5:
                break
            left=tuple(v for v in up if v!=a)
            pi[a]=i
            yield from generate(i+1,left+(i,),down,q+1+x)
            for y,b in enumerate(reversed(down)):
                if q+1+x+y>5:
                    break
                pi[i]=b
                yield from generate(i+1,left,tuple(v for v in down if v!=b),q+1+x+y)
        for y,b in enumerate(reversed(down)):
            if q+1+y>5:
                break
            pi[i]=b
            yield from generate(i+1,up,tuple(v for v in down if v!=b)+(i,),q+1+y)

    yield from generate(0,(),(),0)


@cache
def changes(t):
    m=len(t)
    inverse=tuple(t.index(i) for i in range(m))
    options=[]
    for invert,p in enumerate((t,inverse)):
        for sign in (1,-1):
            for j in range(m):
                u=tuple((sign*(p[(sign*(j+i))%m]-sign*j))%m for i in range(m))
                options.append((u,sign== -1,j,bool(invert)^(sign== -1)))
    least=min(v[0] for v in options)
    return least,[(rev,j,swap) for u,rev,j,swap in options if u==least]


def forms(t,g,b):
    n=len(t)+sum(g)
    u,actions=changes(t)
    for rev,j,swap in actions:
        y=g[::-1] if rev else g
        yield u,y[j:]+y[:j],n-b if swap else b


def canonical(t,g,b):
    return min(forms(t,g,b),key=lambda v:(tuple(x%3 for x in v[1]),v[1],v[2]))


def signature(perm):
    n=len(perm)
    sites=[i for i,v in enumerate(perm) if i!=v]
    ranks={v:i for i,v in enumerate(sites)}
    t=tuple(ranks[perm[i]] for i in sites)
    g=tuple((j-i-1)%n for i,j in zip(sites,sites[1:]+sites[:1]))
    return t,g


def minimal_inputs(t):
    m=len(t)
    for r in product(range(3),repeat=m):
        if canonical(t,r,0)[1]!=r:
            continue
        h=m+sum(r)
        first=h+3*max(0,(13-h)//3)
        for n in (first,first+3):
            for indices in combinations_with_replacement(range(m),(n-h)//3):
                values=list(r)
                for i in indices:
                    values[i]+=3
                g=tuple(values)
                for b in {n//2,(n+1)//2}:
                    if canonical(t,g,b)==(t,g,b):
                        yield t,g,b


class Catalog:
    def __init__(self):
        self.growing=defaultdict(list)
        self.isolated={}

    def register(self,t,g,b,identifier,growing):
        n=len(t)+sum(g)
        if not growing:
            self.isolated[canonical(t,g,b)]=identifier
            return
        for u,y,width in forms(t,g,b):
            key=u,tuple(x%3 for x in y),width%3
            row=y,width,n-width,identifier
            if row not in self.growing[key]:
                self.growing[key].append(row)

    def witness(self,t,g,b):
        n=len(t)+sum(g)
        for y,left,right,identifier in self.growing.get((t,tuple(x%3 for x in g),b%3),()):
            if left<=b and right<=n-b and all(v<=w for v,w in zip(y,g)):
                return identifier
        return None


def check_cover(m,bank):
    orders=list(derangements(m))
    assert len(orders)==len(set(orders))=={7:238,8:280,9:168,10:42}[m]
    roots=sorted(t for t in orders if changes(t)[0]==t)
    used=set()
    total=branches=children=0
    for t in roots:
        for u,g,b in minimal_inputs(t):
            total+=1
            proof=bank.witness(u,g,b)
            if proof is not None:
                used.add(proof)
                continue
            key=canonical(u,g,b)
            assert key in bank.isolated,(m,key)
            used.add(bank.isolated[key])
            branches+=1
            for i,j in combinations_with_replacement(range(m),2):
                y=list(g)
                y[i]+=3
                y[j]+=3
                child=canonical(u,tuple(y),b+3)
                proof=bank.witness(*child)
                assert proof is not None,(m,child)
                used.add(proof)
                children+=1
    return len(roots),total,branches,children,used


def verify(m):
    bank=Catalog()
    path=Path(__file__).with_name(f'defect_five_{m}_words.txt.gz')
    with gzip.open(path,'rt') as records:
        for idx,line in enumerate(records):
            flag,n,b,encoded,*moves=line.split()
            n,b=int(n),int(b)
            perm=tuple(int(v,36) for v in encoded)
            assert len(perm)==n and sorted(perm)==list(range(n))
            t,g=signature(perm)
            assert len(t)==m
            defect=sum(abs(v-i) for i,v in enumerate(t))-sum(v>w for i,v in enumerate(t) for w in t[i+1:])
            assert defect==5
            p=[(v+b)%n for v in perm]
            word=list(map(int,moves))
            assert len(word)<=(b*(n-b)+4)//3 and replay(p,word,True)==list(range(n))
            assert flag in ('G','I')
            if flag=='G':
                assert all(left and right for right,left in supported_gaps(p,b,word))
            bank.register(t,g,b,idx,flag=='G')
    roots,total,branches,children,used=check_cover(m,bank)
    print(m,'marks;',roots,'orders;',total,'base layouts;',branches,'branches;',
          children,'children;',idx+1,'verified literal words.')


if __name__=='__main__':
    verify(int(sys.argv[1]) if len(sys.argv)>1 else 7)
