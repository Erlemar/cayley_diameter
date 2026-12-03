"""Verify 21-site one-crossing diagrams having exactly two moving cycles."""
from argparse import ArgumentParser
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_adjacent_layers import support_orbits
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_noncrossing_rotations import block_geometry
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_crossing_two_cycles.tsv')


def order_on_blocks(m,size,ends,offset):
    p=[(j+1)%size if j<size else size+(j-size+1)%(m-size) for j in range(m)]
    a,b,c=ends
    p[a],p[b],p[c]=p[b],p[c],p[a]
    return tuple((p[(j-offset)%m]+offset)%m for j in range(m))


def controls():
    for m in range(5,10):
        generated={order_on_blocks(m,w,e,s) for w in range(3,m-1)
                   for e in combinations(range(w),3) for s in range(m)}
        actual=set()
        for p in permutations(range(m)):
            if any(y==i for i,y in enumerate(p)) or sum(y>i for i,y in enumerate(p))!=m-3:
                continue
            if q_value(p)!=m-2:
                continue
            cycles,crossing=block_geometry(p)
            if len(cycles)==2:
                assert not crossing
                actual.add(p)
        assert actual==generated and len(actual)==m*comb(m-1,4)
    assert sum(comb(21,m)*m*comb(m-1,4) for m in range(5,22))==6667960320
    print('Two-cycle generators match literal permutations through nine sites',flush=True)


def records():
    rows={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        m,method,*data=line.split()
        m=int(m)
        v=tuple(map(int,data))
        cores=2*m*comb(m-1,4)
        supports=(support_orbits(21,m)+comb(10,m//2))//2
        assert 11<=m<=15 and m not in rows and method in ('ordinary','geometric')
        assert len(v)==8 and v[0]==11*supports*cores==sum(v[1:]) and v[-1]==0
        rows[m]=method,v
    assert set(rows)==set(range(11,16))
    assert sum(v[0] for _,v in rows.values())==2822887650
    assert sum(v[-2] for _,v in rows.values())==41140156
    print('Completed physical support sizes',*sorted(rows),flush=True)
    print('Geometric tests',sum(v[0] for _,v in rows.values()),
          'final physical charts',sum(v[-2] for _,v in rows.values()),flush=True)
    return rows


def replay(graphs,tables,rows,selected):
    graphs=graphs.resolve()
    for cap in (37,38):
        f=graphs/f'priority-projected{cap}'
        assert (file_hash(f),file_hash(Path(str(f)+'.bin')))==GRAPH_DIGESTS[cap]
        assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,env=build_physical_search(tables,work,'verify_twentyone_rotation_defects.cpp')
        for m,(method,expected) in rows.items():
            if selected and m!=selected:
                continue
            option='--two-blocks' if method=='ordinary' else '--geometric-blocks'
            cmd=[exe,graphs,str(m-2),str(m),'0','1',option]
            data=subprocess.check_output(cmd,text=True,cwd=work,env=env).splitlines()
            assert not any(s.startswith('Open') for s in data)
            lines=[s.split() for s in data if s.startswith('Defect ')]
            assert len(lines)==11
            for b,v in enumerate(lines):
                assert tuple(map(int,v[1:6:2]))==(m-2,m,b)
                assert int(v[7])==2*m*comb(m-1,4) and int(v[11])==int(v[7])*int(v[9])
            assert tuple(map(sum,zip(*(map(int,v[11::2]) for v in lines))))==expected
            print('Replayed support',m,'physical charts',expected[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--support',type=int)
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    controls()
    rows=records()
    if args.support and args.support not in rows:
        parser.error('The requested support size is absent from the ledger.')
    if args.graphs:
        replay(args.graphs,args.tables,rows,args.support)
