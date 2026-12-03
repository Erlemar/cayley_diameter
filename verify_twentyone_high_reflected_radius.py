"""Verify the upper end of the 21-site reflected-radius range and its exact top spheres."""
from argparse import ArgumentParser
from math import comb
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

from verify_reflected_top_layers import quotient_distances
from verify_reflection_energy import best_lift, circular_triples
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_rotation_radius import records as rotation_rows
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_high_reflected_radii.tsv')


def cuts_and_degrees():
    tested=0
    for n in range(3,9):
        f=(n-1)**2//4
        h=n//2
        table=quotient_distances(n)
        for p,tau in table.items():
            c=circular_triples(p)
            rho=table[tuple(-v%n for v in p)]
            edges=[(p[j],p[i]) for i in range(n) for j in range(i+1,n) if p[i]>p[j]]
            assert c==n*len(edges)-sum((y-i)**2 for i,y in enumerate(p))
            degrees=0
            for z in range(n):
                linear=[(p[(z+i)%n]-p[z])%n for i in range(n)]
                degrees+=sum(x>y for i,x in enumerate(linear) for y in linear[i+1:])
                cuts=(z,(z+h)%n)
                bad=sum(any(a<=j<b for j in cuts) for a,b in edges)
                assert len(edges)-2*bad<=f-rho
            assert degrees==3*c and c<=n*(f-rho)
            assert n*tau==c+best_lift([(y-i)%n for i,y in enumerate(p)])[0]
            assert n*rho==comb(n,3)-c+best_lift([(y+i)%n for i,y in enumerate(p)])[0]
            tested+=1
    p=tuple(range(9))+(10,11,12,13,14,15,16,17,18,20,9,19)
    c=circular_triples(p)
    assert 1330-c+best_lift([(y+i)%21 for i,y in enumerate(p)])[0]==21*91
    assert c+best_lift([(y-i)%21 for i,y in enumerate(p)])[0]==21*11
    assert sum(21*comb(20+d,d) for d in range(9))==90135045
    print('Cut inequalities and exact anchor degrees on rotation classes',tested,flush=True)


def records():
    low=rotation_rows()
    rows={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        mode,*numbers=line.split()
        r,s,k,*stats=map(int,numbers)
        assert mode in ('metric','plain','seams','pruned') and s==r%2==k%2
        assert (mode,r,k) not in rows and len(stats)==6 and stats[-1]==0
        masks,visits,leaves,annulus,charts,_=stats
        assert 0<masks<=visits and 0<=annulus<=leaves<=visits and charts<=21*annulus
        if mode=='metric':
            assert k==10-s and annulus==0
        else:
            assert all(j in low for j in range(14+s,k+1,2))
        rows[mode,r,k]=[r,s,k,*stats]
    assert {('metric',92,10),('metric',93,9)}<=rows.keys()
    for s in (0,1):
        physical=[v[0] for (mode,_,_),v in rows.items() if mode!='metric' and v[1]==s]
        print('Sign',s,'all reflected radii from',min(physical),'meet the physical cap',flush=True)
    return rows


def replay(rows,mode,r,k,graphs,tables):
    expected=rows[mode,r,k]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        if mode=='metric':
            exe=work/'metric'
            subprocess.run([os.environ.get('CXX','c++'),'-DWRAPPED4_METRIC_ONLY','-O3','-std=c++17',
                            Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
            env=None
            graph='unused'
        else:
            graph=graphs.resolve()
            cap=38-r%2
            g=graph/f'priority-projected{cap}'
            assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
            assert file_hash(graph/f'priority-edges{cap}')==EDGE_HASHES[cap]
            exe,env=build_physical_search(tables,work,'verify_twentyone_high_reflected_radius.cpp')
        cmd=[exe,graph,str(r),str(r%2),str(k)]
        if mode!='plain':
            cmd.append('--'+mode)
        data=subprocess.check_output(cmd,cwd=work,env=env,text=True).splitlines()
        reported=[list(map(int,line.split()[1::2])) for line in data if line.startswith('Threshold ')]
        assert reported==[expected] and not any(line.startswith('Metric witness') for line in data)
        print('Reproduced',mode,'threshold',r,'visits',expected[4],'charts',expected[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--case',nargs=3,metavar=('MODE','RADIUS','KNOWN'))
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    cuts_and_degrees()
    rows=records()
    if args.case:
        mode,r,k=args.case
        key=(mode,int(r),int(k))
        if key not in rows or (mode!='metric' and not args.graphs):
            parser.error('Select a certified row and supply both directories for a physical replay.')
        replay(rows,*key,args.graphs,args.tables)
