"""Check the signed physical bounds at rotations of a 21-site winding-two cycle."""
from argparse import ArgumentParser
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_adjacent_layers import support_orbits
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_noncrossing_rotations import block_geometry, winding_two_controls
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_winding_two_cycles.tsv')


def cycle(n,support,ends):
    p=list(range(n))
    for i,x in enumerate(support):
        p[x]=support[(i+1)%len(support)]
    for a,b in zip(ends,ends[1:]+ends[:1]):
        p[support[a]]=support[(b+1)%len(support)]
    return p


def controls():
    winding_two_controls()
    total=0
    for n in range(3,11):
        for m in range(3,n+1):
            for support in combinations(range(n),m):
                for r in range(3,m+1,2):
                    for ends in combinations(range(m),r):
                        p=cycle(n,support,ends)
                        neighbor=[(y-1)%n for y in p]
                        assert (q_value(p),q_value(neighbor))==(m+r-4,n-m+r-1)
                        if n-m<=1:
                            blocks,cross=block_geometry(neighbor)
                            bad=[c for c in blocks if c!=sorted(c)]
                            assert not cross and len(bad)<=1
                            if bad:
                                c=sorted(bad[0])
                                assert len([b for b in blocks if len(b)>1])==1
                                assert sum(neighbor[x]<x for x in c)==2
                                assert sum(neighbor[x]!=y for x,y in zip(c,c[1:]+c[:1]))==3
                        total+=1
    print('Labeled winding-two orders and complementary defects checked',total,flush=True)


def records():
    rows={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        m,r,*v=map(int,line.split())
        bracelets=(support_orbits(21,m)+comb(10,m//2))//2
        assert (m,r) not in rows and 3<=r<=m<=21 and r%2 and m>=10
        assert len(v)==8 and v[0]==11*2*comb(m,r)*bracelets==sum(v[1:]) and v[-1]==0
        rows[m,r]=tuple(v)
    needed=lambda m,r: m>=10 and min(m+r-4,21-m+r-1)>8
    expected={(m,r) for m in range(3,22) for r in range(3,m+1,2) if needed(m,r)}
    assert set(rows)==expected and len(rows)==68
    assert sum(v[0] for v in rows.values())==2767521086
    assert sum(v[-2] for v in rows.values())==43389813
    assert comb(21,3)*2**18==348651520
    finished=[]
    for r in range(3,22,2):
        if all((m,r) in rows for m in range(r,20) if needed(m,r)):
            finished.append(r)
    supports=[m for m in range(3,22) if m>=20 or all(
        (m,r) in rows for r in range(3,m+1,2) if needed(m,r))]
    count=sum(comb(21,m)*comb(m,r) for m in range(3,22) for r in range(3,m+1,2)
              if not needed(m,r) or m>=20 or (m,r) in rows)
    all_orders=sum(comb(21,m)*(2**(m-1)-m) for m in range(3,22))
    assert count==all_orders==5208156505 and 2*count-4*comb(21,4)==10416289070
    # Two-step rotation and its split at source sites 0 and 2 give the two lower witnesses.
    rotation=[(i+2)%21 for i in range(21)]
    odd=rotation.copy()
    odd[0],odd[2]=odd[2],odd[0]
    assert sorted(map(len,block_geometry(odd)[0]))==[1,20] and sum(y<i for i,y in enumerate(odd))==2
    relative=[(y-2)%21 for y in odd]
    assert q_value(relative)==1
    print('Complete numbers of breaks',*finished,'complete support sizes',*supports,flush=True)
    print('Certified forward relative boards',count,'of',all_orders,
          'complete physical rows',len(rows),flush=True)
    return rows


def replay(graphs,tables,rows,selected):
    graphs=graphs.resolve()
    for cap in (37,38):
        graph=graphs/f'priority-projected{cap}'
        assert (file_hash(graph),file_hash(Path(str(graph)+'.bin')))==GRAPH_DIGESTS[cap]
        assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,env=build_physical_search(tables,work,'verify_twentyone_rotation_defects.cpp')
        for (m,r),expected in rows.items():
            if selected and (m,r)!=tuple(selected):
                continue
            q=m+r-4
            cmd=[exe,graphs,str(q),str(m),'0','1','--two-runs']
            data=subprocess.check_output(cmd,cwd=work,env=env,text=True).splitlines()
            assert not any(line.startswith('Open ') for line in data)
            lines=[line.split() for line in data if line.startswith('Defect ')]
            assert len(lines)==11
            for b,v in enumerate(lines):
                assert tuple(map(int,v[1:6:2]))==(q,m,b)
                assert int(v[7])==2*comb(m,r) and int(v[11])==int(v[7])*int(v[9])
            assert tuple(map(sum,zip(*(map(int,v[11::2]) for v in lines))))==expected
            print('Replayed support',m,'breaks',r,'physical charts',expected[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--case',type=int,nargs=2,metavar=('SUPPORT','BREAKS'))
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    controls()
    rows=records()
    if args.case and tuple(args.case) not in rows:
        parser.error('The requested row is absent from the ledger.')
    if args.graphs:
        replay(args.graphs,args.tables,rows,args.case)
