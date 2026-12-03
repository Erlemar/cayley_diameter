"""Verify the sharp diameter bound for an ordered cycle with arbitrary gap orders."""
from collections import Counter, deque
from functools import cache
from itertools import accumulate, permutations
from pathlib import Path

from wrapped4_layers import band_budget
from wrapped4_rotation_words import rotation_distance
from wrapped4_single_site import turn


def cap(n):
    return (n*n//4+4)//3


def linear(s):
    """Uniform padded upper bound for an arbitrary permutation of an s-site arc."""
    if s<=1:
        return 0
    if s==2:
        return 5
    if s<=5:
        return 6
    return (s*(s-1)//2+4)//3


def parts(total,top):
    if total==0:
        yield ()
    for first in range(min(top,total),0,-1):
        for rest in parts(total-first,first):
            yield (first,)+rest


def by_gap(n,s):
    h=n//2
    j=h-(s-1)
    return s-1>=6 and j*(j+n%2)<=h-4


def chart(n,s,inversions):
    return (n+1-2*s+inversions+band_budget(1)+band_budget(n-1))//3


def simple(sizes):
    n=sum(sizes);s=max(sizes);m=len(sizes)
    if by_gap(n,s):
        return True
    inv=sum(v*(v-1)//2 for v in sizes)
    rot=rotation_distance(n,1)
    front=min(sum(linear(v) for v in sizes),(inv+band_budget(n))//3)
    arc_swaps=sum(5+2*((v-1)//3) for v in sizes)-(5+2*((s-1)//3))
    center_line=(2*(n-s)-m+1+band_budget(n))//3
    center_line-=(center_line-m+1)%2
    isolated=min(arc_swaps,center_line)+sum(linear(v-1) for v in sizes)
    return min(front+rot,chart(n,s,inv),isolated)<=cap(n)


def pareto(states):
    final=[]
    for row in sorted(set(states),reverse=True):
        if not any(all(x>=y for x,y in zip(v,row)) for v in final):
            final.append(row)
    return final


@cache
def nine():
    identity=bytes(range(9))
    generators=[]
    for i in range(6):
        for d in (1,-1):
            v=list(identity)
            turn(v,i,4,d)
            generators.append(bytes.maketrans(identity,bytes(v)))
    ds={identity:0};queue=deque([identity])
    while queue:
        v=queue.popleft();depth=ds[v]+1
        for g in generators:
            u=v.translate(g)
            if u not in ds:
                ds[u]=depth
                queue.append(u)
    assert len(ds)==362880
    return ds


@cache
def padded(p):
    s=len(p)
    return min(nine()[bytes((*range(i),*(v+i for v in p),*range(i+s,9)))]
               for i in range(10-s))


@cache
def local(s):
    rows=[]
    for t in permutations(range(s-1)):
        p=(s-1,)+t
        inv=sum(x>y for j,x in enumerate(p) for y in p[j+1:])
        rows.append((inv,padded(p),padded(t)))
    return pareto(rows)


@cache
def combined(sizes):
    if not sizes:
        return [(0,0,0)]
    return pareto(tuple(x+y for x,y in zip(a,b))
                  for a in combined(sizes[1:]) for b in local(sizes[0]))


def canonical(s):
    return min(v[j:]+v[:j] for v in (s,s[::-1]) for j in range(len(s)))


def verify():
    words={}
    for line in Path(__file__).with_name("center_cycle_words.txt").read_text().splitlines():
        token,*tail=line.split()
        s=tuple(map(int,token.split(',')));letters=list(map(int,tail))
        n=sum(s);sites=list(accumulate((0,)+s[:-1]));p=list(range(n))
        for i,j in enumerate(sites):
            p[j]=sites[(i+1)%len(sites)]
        for v in letters:
            assert 1<=abs(v)<=n
            turn(p,abs(v)-1,4,1 if v>0 else -1)
        assert p==list(range(n)) and canonical(s)==s and s not in words
        words[s]=len(letters)
    required=set()
    counts=Counter()
    for n in range(20,92):
        h=n//2
        for s in range(1,h+2):
            if by_gap(n,s):
                continue
            full,last=divmod(n,s)
            inv=full*s*(s-1)//2+last*(last-1)//2
            if chart(n,s,inv)<=cap(n):
                continue
            assert n<=34
            for rest in parts(n-s,s):
                sizes=(s,)+rest
                if simple(sizes):
                    continue
                counts[n]+=1
                assert n in (20,21) and s<=8
                budgets=[cap(n)-internal for inv,front,internal in combined(sizes)
                         if chart(n,s,inv)>cap(n) and front+rotation_distance(n,1)>cap(n)]
                if not budgets:
                    continue
                for order in set(permutations(sizes)):
                    v=canonical(order)
                    assert words[v]<=min(budgets)
                    required.add(v)
    assert required==words.keys()
    print(f"Finite size lists {dict(counts)}. Verified {len(words)} literal cycle words and the nine-site table.")


if __name__=="__main__":
    verify()
