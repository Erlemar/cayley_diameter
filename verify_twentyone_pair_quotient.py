"""Check signed costs for arbitrary turns before the four possible interval gathers."""
from functools import lru_cache
from hashlib import sha256
from heapq import heappop,heappush
from itertools import combinations
from pathlib import Path
from random import Random
import os
import subprocess

from verify_twentyone_adjacent_layers import PROJECT
from verify_eight_alternating_runs import cost
from verify_twentyone_sliding_windows import read_edges
from wrapped4_single_site import turn


def compile_program(work):
    program=work/'pair-quotient'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-I'+str(work),
                    str(PROJECT/'verify_twentyone_pair_quotient.cpp'),'-o',str(program)],check=True)
    return program


def small(work,program):
    n,h=7,3
    masks=[sum(1<<x for x in sites) for sites in combinations(range(n),h)]
    rng=Random(697)
    states=[(m,a,c,p) for m in masks for a in range(n) if m>>a&1
            for c in range(n) if not m>>c&1 for p in range(2)]
    prices={}
    queue=[]
    seeds=work/'seven-quotient-seeds'
    with seeds.open('w') as file:
        for m,a,c,p in rng.sample(states,55):
            d=p+2*rng.randrange(5)
            prices[m,a,c,p]=d
            heappush(queue,(d,(m,a,c,p)))
            print(m,a,c,p,d,file=file)
    moves=[]
    for s in range(n):
        for d in (-1,1):
            g=list(range(n))
            turn(g,s,4,d)
            moves.append(g)
    while queue:
        v,state=heappop(queue)
        if v!=prices[state]:
            continue
        m,a,c,p=state
        for g in moves:
            key=sum(1<<g[x] for x in range(n) if m>>x&1),g[a],g[c],1-p
            if v+1<prices.get(key,1000):
                prices[key]=v+1
                heappush(queue,(v+1,key))
    assert len(prices)==840
    prefix=work/'seven-quotient-'
    subprocess.run([str(program),'--literal',str(n),'9',str(seeds),str(prefix)],
                   stdout=subprocess.DEVNULL,check=True)
    for d in range(10):
        actual=read_edges(Path(str(prefix)+str(d)))
        for m,a,c,p in states:
            if p==d%2:
                assert bool(actual[m][a]>>c&1)==(prices[m,a,c,p]>d)
    print('Literal weighted seven-site shortest paths checked on all',len(prices),'signed states',flush=True)


def check_boundaries(work,program):
    profiles={}
    for w in (9,10,11,12):
        profiles[w]=[tuple(map(int,row.split())) for row in (work/f'w4marked{w}ends.txt').read_text().splitlines()]
    @lru_cache(None)
    def maxima(w,odd,e,l,r,f,z):
        first=[x[3:] for x in profiles[w] if (l<0 or x[1]==l) and (r<0 or x[2]==r)]
        other=[x[3:] for x in profiles[21-w] if (f<0 or x[1]==f) and (z<0 or x[2]==z)]
        splits=[(i,e-i,((w-i)*(e-i)+cost(w-i,e-i)+i*(21-w-e+i)+cost(i,21-w-e+i))//3)
                for i in range(max(0,e-(21-w)),min(w,e)+1)]
        return max(min(a[i]+b[j]+k for i,j,k in splits)
                   for a in first for b in other if (a[0]+b[0])%2==odd)
    data=subprocess.check_output([str(program),'--boundary-check'],cwd=work,text=True).splitlines()
    for line in data:
        w,t,o,m,a,c,sign,value=map(int,line.split())
        if (w,o)==(10,0): physical=m
        elif (w,o)==(10,1): physical=m^(1<<a)^(1<<c)
        elif (w,o)==(9,1): physical=m^(1<<a)
        else:
            assert (w,o)==(10,11)
            physical=((1<<21)-1)^(m|(1<<c))
        assert physical==sum(1<<((t+j)%21) for j in range(w))
        # Read constraints directly from the two marked ranks at this origin.
        marks={0:a,10:c}
        ar,br,fc,zc=(marks.get(i%21) for i in (o,o+w-1,o+w,o-1))
        l,r=[-1 if x is None else (x-t)%21 for x in (ar,br)]
        f,z=[-1 if x is None else (x-t-w)%21 for x in (fc,zc)]
        assert maxima(w,sign,(o-t)%21,l,r,f,z)==value
    assert data
    print('Independent two-block price projections',len(data),flush=True)


def verify(work,tables,program):
    manifest={name:digest for digest,name in (v.split() for v in (work/'PHYSICAL-SHA256SUMS.txt').read_text().splitlines())}
    for w in (9,10,11,12):
        name=f'w4marked{w}ends.txt'
        source=(tables/name).resolve()
        assert sha256(source.read_bytes()).hexdigest()==manifest[name]
        if not (work/name).exists():
            (work/name).symlink_to(source)
    check_boundaries(work,program)
    result=subprocess.check_output([str(program),'--physical',str(work/'edges'),str(work/'quotient')],
                                   cwd=work,text=True)
    covered={int(v[1]):int(v[5]) for row in result.splitlines() if (v:=row.split()) and v[0]=='Budget'}
    assert {v:covered[v] for v in (36,37,38)}=={36:15043062,37:27285362,38:34964853}
    print('Physical two-mark quotient, signed coverage out of 38,798,760 states',
          *(covered[v] for v in (36,37,38)),flush=True)
