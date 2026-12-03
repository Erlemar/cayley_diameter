"""Count and verify the six noncrossing gaps around a triangle in a doubled circle."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_triangle_gaps.tsv')


def compositions(total,parts):
    for cuts in combinations(range(total+parts-1),parts-1):
        end=(-1,*cuts,total+parts-1)
        yield tuple(b-a-1 for a,b in zip(end,end[1:]))


def orbit(shape):
    return {v[j:]+v[:j] for v in (shape,shape[::-1]) for j in range(6)}


def gap_counts(maximum,low,high):
    counts=[1]
    for s in range(1,maximum+1):
        def extend(markers):
            x=markers[-1]
            if x==s:
                return 1
            return sum(counts[y-x-1]*extend((*markers,y)) for y in range(x+1,s+1)
                       if counts[y-x-1] and all(not low<=y-old<=high for old in markers))
        counts.append(extend((0,)))
    return counts


@lru_cache(None)
def matchings(n):
    if n==0:
        return ((),)
    return tuple(((0,2*k+1),)+tuple((a+1,b+1) for a,b in inside)
                 +tuple((a+2*k+2,b+2*k+2) for a,b in outside)
                 for k in range(n) for inside in matchings(k) for outside in matchings(n-k-1))


def closed_interval(pairs,start,end,modulus):
    return all(((a-start)%modulus<end)==((b-start)%modulus<end) for a,b in pairs)


def small():
    compared=0
    for n in range(3,9):
        low=(n+2)//3
        high=n-low
        admissible=[]
        for s in range(n-2):
            admissible.append([pairs for pairs in matchings(s) if not any(
                closed_interval(pairs,x,2*w,2*n) for w in range(low,min(high,s)+1)
                for x in range(2*(s-w)+1))])
        assert list(map(len,admissible))==gap_counts(n-3,low,high)
        literal=set()
        for p in permutations(range(n)):
            if q_value(p)-sum(y>i for i,y in enumerate(p))!=1:
                continue
            pairs=[(2*i,(2*y-1)%(2*n)) for i,y in enumerate(p)]
            if not any(closed_interval(pairs,x,2*w,2*n) for x in range(2*n) for w in range(low,high+1)):
                literal.add(p)
        generated=set()
        for shape in compositions(n-3,6):
            if shape!=min(orbit(shape)):
                continue
            start=[0]
            for a in shape:
                start.append(start[-1]+1+2*a)
            for gaps in product(*(admissible[a] for a in shape)):
                edges=[(start[j],start[j+3]) for j in range(3)]
                edges.extend((start[j]+1+a,start[j]+1+b) for j,inside in enumerate(gaps) for a,b in inside)
                for direction in (-1,1):
                    for shift in range(2*n):
                        board=[None]*n
                        for u,v in edges:
                            a,b=(direction*u+shift)%(2*n),(direction*v+shift)%(2*n)
                            if a%2:
                                a,b=b,a
                            board[a//2]=(b+1)//2%n
                        generated.add(tuple(board))
        assert generated==literal
        compared+=len(literal)
    print('Small labeled one-crossing diagrams without a central closed arc',compared,flush=True)


def volumes():
    counts=gap_counts(18,8,13)
    assert counts[8:14]==[0]*6 and counts[14:]==[17424,17424,52272,174240,609840]
    shapes=[]
    outside=0
    for s in compositions(18,6):
        ways=prod(counts[x] for x in s)
        if not ways:
            continue
        sym=orbit(s)
        if min(sym)==s:
            shapes.append((s,ways))
            outside+=7*len(sym)*ways
    assert len(shapes)==1465 and sum(w for _,w in shapes)==335667992
    assert outside==26523982380 and comb(42,18)-outside==327173138670
    print('Source phases with a central closed arc',comb(42,18)-outside,'without',outside,flush=True)
    return shapes


def records(shapes):
    rows={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        k,shards,*v=map(int,line.split())
        assert shards==32 and 0<=k<32 and k not in rows and len(v)==7
        expected=shapes[k::32]
        assert v[0]==len(expected) and v[1]==v[2]==sum(w for _,w in expected)
        assert v[-1]==0 and v[-2]<=v[-3]<=21*v[-4] and v[-4]<=v[1]
        rows[k]=tuple(v)
    print('Completed physical shards',len(rows),'of 32, final charts',sum(v[-2] for v in rows.values()),flush=True)
    return rows


def replay(graphs,tables,rows,selected):
    graphs=graphs.resolve()
    for cap in (37,38):
        g=graphs/f'priority-projected{cap}'
        assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
        assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,env=build_physical_search(tables,work,'verify_twentyone_one_crossing.cpp')
        for k,v in rows.items():
            if selected is not None and selected!=k:
                continue
            data=subprocess.check_output([exe,graphs,str(k),'32'],text=True,cwd=work,env=env).splitlines()
            output=[list(map(int,s.split()[1::2])) for s in data if s.startswith('Shard ')]
            assert output==[[k,32,*v]] and not any(s.startswith('Open') for s in data)
            print('Replayed triangle-gap shard',k,'physical charts',v[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--shard',type=int)
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and give both physical directories together.')
    small()
    rows=records(volumes())
    if args.shard is not None and args.shard not in rows:
        parser.error('Select a completed physical shard.')
    if args.graphs:
        replay(args.graphs,args.tables,rows,args.shard)
