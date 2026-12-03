"""Count the moved supports in both neighboring charts of one-crossing permutations."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_adjacent_layers import support_orbits
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_crossing_support_rows.tsv')


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def placements(n,a,b):
    if b==0:
        return choose(n,a)
    if b==n:
        return int(a==0)
    return sum(n*choose(b-1,r-1)*choose(n-b-1,r-1)//r*choose(n-b-r,a)
               for r in range(1,min(b,n-b)+1))


def joint(n):
    result=Counter()
    for q in range(2,n):
        moments={(a,b):placements(n,a,b)*choose(n-a-b,q-b+1)*choose(n-a-b,q-b-2)
                 for a in range(n+1) for b in range(n+1-a)}
        for a in range(n,-1,-1):
            for b in range(n-a,-1,-1):
                raw=moments[a,b]
                if not raw:
                    continue
                assert raw>0
                result[q,n-a,n-b]=raw
                for i in range(a+1):
                    for j in range(b+1):
                        if (i,j)!=(a,b):
                            moments[i,j]-=choose(a,i)*choose(b,j)*raw
    assert all(v==result[n+1-q,b,a] for (q,a,b),v in result.items())
    assert sum(result.values())==choose(2*n,n-3)
    return result


def small():
    for n in range(3,10):
        actual=Counter()
        for p in permutations(range(n)):
            q=q_value(p)
            if q-sum(y>i for i,y in enumerate(p))==1:
                m=sum(y!=i for i,y in enumerate(p))
                other=sum(y!=(i+1)%n for i,y in enumerate(p))
                actual[q,m,other]+=1
        assert joint(n)==actual
    print('Adjacent defects and both moved supports agree with every permutation through nine sites',flush=True)


def covered(q,m):
    return q<=8 or 2*q-m<=2 or m-q<=2


def extra_rows():
    rows={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        q,m,*stats=map(int,line.split())
        forward=sum((-1)**j*choose(m,j)*choose(m-j,q+1)*choose(m-j,q-2) for j in range(m+1))
        bracelets=(support_orbits(21,m)+choose(10,m//2))//2
        assert q in (9,10,11) and m>q+2 and m!=2*q-2 and (q,m) not in rows
        assert len(stats)==8 and stats[0]==11*2*forward*bracelets==sum(stats[1:]) and stats[-1]==0
        rows[q,m]=tuple(stats)
    return rows


def populations():
    table=joint(21)
    yes=sum(v for (q,m,u),v in table.items() if covered(q,m) or covered(22-q,u))
    total=sum(table.values())
    assert (yes,total)==(57125894098,353697121050)
    print('Specified pair of neighboring phases, covered',yes,'total',total,'remaining',total-yes,flush=True)
    rows=extra_rows()
    certified=lambda q,m:covered(q,m) or (q,m) in rows
    extra=sum(v for (q,m,u),v in table.items() if certified(q,m) or certified(22-q,u))
    assert extra>=71591867158 and (10,13) in rows
    print('Including the completed individual support rows',extra,'remaining',total-extra,flush=True)
    return rows


def replay(graphs,tables,rows,selected):
    graphs=graphs.resolve()
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,env=build_physical_search(tables,work,'verify_twentyone_rotation_defects.cpp')
        for (q,m),stats in rows.items():
            if selected and (q,m)!=tuple(selected):
                continue
            cap=38-q%2
            g=graphs/f'priority-projected{cap}'
            assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
            assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
            data=subprocess.check_output([exe,graphs,str(q),str(m),'0','1','--one-crossing'],
                                         text=True,cwd=work,env=env).splitlines()
            assert not any(line.startswith('Open') for line in data)
            lines=[s.split() for s in data if s.startswith('Defect ')]
            assert len(lines)==11
            for b,v in enumerate(lines):
                assert tuple(map(int,v[1:6:2]))==(q,m,b) and int(v[11])==int(v[7])*int(v[9])
            assert tuple(map(sum,zip(*(map(int,v[11::2]) for v in lines))))==stats
            print('Replayed defect',q,'support',m,'physical charts',stats[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--case',type=int,nargs=2,metavar=('DEFECT','SUPPORT'))
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    small()
    rows=populations()
    if args.case and tuple(args.case) not in rows:
        parser.error('The requested row is absent from the physical ledger.')
    if args.graphs:
        replay(args.graphs,args.tables,rows,args.case)
