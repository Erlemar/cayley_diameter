"""Check rotation defects of noncrossing partitions and their 21-site physical certificates."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_adjacent_layers import noninvolution_counts, support_orbits
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_noncrossing_defect_layers.tsv')


def narayana(n,k):
    if not n:
        return int(k==0)
    return comb(n,k)*comb(n,k-1)//n if 1<=k<=n else 0


def no_singletons(m,k):
    return sum((-1)**j*comb(m,j)*narayana(m-j,k-j) for j in range(k+1)) if k>=0 else 0


def block_geometry(p):
    n=len(p)
    cycles=[]
    membership=[-1]*n
    for i in range(n):
        if membership[i]>=0:
            continue
        cycle=[]
        j=i
        while membership[j]<0:
            membership[j]=len(cycles)
            cycle.append(j)
            j=p[j]
        cycles.append(cycle)
    crossing=any(membership[a]==membership[c] and membership[b]==membership[d]
                 and membership[a]!=membership[b] for a,b,c,d in combinations(range(n),4))
    return cycles,crossing


def winding_two_controls():
    for a in range(3,14):
        histogram=Counter()
        for mask in range(1<<(a-1)):
            first=[0]+[j for j in range(1,a) if mask&(1<<(j-1))]
            second=[j for j in range(1,a) if not mask&(1<<(j-1))]
            if not second or first[-1]<second[0]:
                continue
            word=first+second
            p=[0]*a
            for i,y in zip(word,word[1:]+[0]):
                p[i]=y
            breaks=sum(p[i]!=(i+1)%a for i in range(a))
            assert q_value(p)==a+breaks-4 and breaks%2 and breaks>=3
            histogram[breaks]+=1
        assert histogram=={r:comb(a,r) for r in range(3,a+1,2)}


def controls():
    total=classified=second_total=0
    phase_counts={}
    for n in range(3,9):
        counts=Counter()
        second=Counter()
        representations=Counter()
        physical=set()
        for p in permutations(range(n)):
            cycles,crossing=block_geometry(p)
            k=len(cycles)
            forward=not crossing and all(c==sorted(c) for c in cycles)
            q=q_value(p)
            neighbor=q_value([(y-1)%n for y in p])
            assert forward==(q+neighbor==n-1)
            extra=q-(n-k)
            winds=sum(j<i for i,j in enumerate(p))
            moving=sum(len(c)>1 for c in cycles)
            assert extra>=0 and extra%2==0
            assert q+neighbor==n-1+2*extra+2*(winds-moving)
            irregular=[c for c in cycles if c!=sorted(c)]
            next_layer=False
            if not crossing and len(irregular)==1:
                c=sorted(irregular[0])
                breaks=sum(p[j]!=y for j,y in zip(c,c[1:]+c[:1]))
                next_layer=(sum(p[j]<j for j in c)==2 and breaks==3)
            assert next_layer==(q+neighbor==n+1)
            if next_layer:
                assert (q,neighbor)==(n-k,k+1)
                second[k]+=1
                second_total+=1
            if forward:
                assert (q,neighbor)==(n-k,k-1)
                rotations=[tuple((y+t)%n for y in p) for t in range(n)]
                values=list(map(q_value,rotations))
                assert min(values)==min(q,neighbor)
                good=[t for t in range(n) if values[t]+values[t-1]==n-1]
                for t in good[1:]:
                    for i,y in enumerate(p):
                        assert {p[(y+j)%n] for j in range(t)}=={(i-j)%n for j in range(t)}
                    if 2<=t<=n-2:
                        assert all((p[j]+j)%n==p[0] for j in range(n))
                representations[q%2,len(good)]+=1
                physical.update(rotations)
                counts[k]+=1
                classified+=1
            total+=1
        assert counts=={k:narayana(n,k) for k in range(1,n+1)}
        assert second=={k:comb(n,k-1)*comb(n,k+2) for k in range(1,n-1)}
        assert sum(second.values())==comb(2*n,n-3)
        assert sum(Fraction(n*v,s) for (_,s),v in representations.items())==len(physical)
        motzkin=sum(comb(n,2*j)*comb(2*j,j)//(j+1) for j in range(n//2+1))
        assert len(physical)==n*(comb(2*n,n)//(n+1)-motzkin+1)
        phase_counts[n]=representations
    winding_two_controls()
    low=21*sum(2*narayana(21,21-q)-comb(21,2*q)*comb(2*q,q)//(q+1) for q in range(9))
    assert low==179185106961
    triangles=sum(comb(21,2*k+3)*2*comb(2*k+3,k) for k in range(10))
    assert triangles==1619353470
    fours=sum(comb(21,2*j+4)*6*comb(2*j+4,j) for j in range(9))
    doubles=sum(comb(21,2*j+6)*2*factorial(2*j+6)//(factorial(j+5)*factorial(j)) for j in range(8))
    assert (fours,doubles)==(3807415206,6359632272)
    print('Labeled geometric controls',total,'forward noncrossing',classified,flush=True)
    low_second=sum(comb(21,k-1)*comb(21,k+2) for k in range(1,20) if k<=7 or k>=13)
    assert comb(42,18)==353697121050 and low_second==41726285510
    print('Adjacent-pair second-layer controls',second_total,'21-site fixed-phase total',
          comb(42,18),'outside block counts',low_second,flush=True)
    print('Distinct certified rotations with outside block counts',low,
          'relative one-triangle diagrams',triangles,flush=True)
    return phase_counts


def trees(small):
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'phase-count'
        source=Path(__file__).with_name('verify_noncrossing_phase_count.cpp')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',source,'-o',exe],check=True)
        for n in (*small,21):
            rows=Counter()
            for line in subprocess.check_output([exe,str(n)],text=True).splitlines():
                size,sign,s,v=map(int,line.split()[1::2])
                assert size==n and (sign,s) not in rows
                rows[sign,s]=v
            if n in small:
                assert rows==small[n]
            else:
                combined=Counter()
                for (_,s),v in rows.items():
                    combined[s]+=v
                assert combined=={1:24181171923,2:285095076,21:21}
                assert sum(combined.values())==comb(42,21)//22
                signed=[sum(Fraction(n*v,s) for (sign,s),v in rows.items() if sign==j)
                        for j in (0,1)]
                assert sum(signed)==510798108702 and all(v.denominator==1 for v in signed)
                print('Distinct 21-site physical boards by sign',*map(int,signed),flush=True)


def rows():
    records={}
    count_cores=cache(noninvolution_counts)
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        kind,q,m,*values=line.split()
        q,m=int(q),int(m)
        counts=tuple(map(int,values))
        assert kind in ('all','oriented') and (kind,q,m) not in records
        cores=count_cores(q)[m] if kind=='all' else 2*no_singletons(m,m-q)
        bracelets=(support_orbits(21,m)+comb(10,m//2))//2
        assert len(counts)==8 and counts[0]==11*cores*bracelets==sum(counts[1:]) and counts[-1]==0
        records[kind,q,m]=counts
    assert all(('all',q,2*q-d) in records for q in (9,10,11) for d in (1,2))
    for q,expected in ((9,(3121733428,9646602)),(10,(3448104880,342083))):
        parts=[records['all' if m>=2*q-2 else 'oriented',q,m] for m in range(q+1,2*q)]
        assert (sum(v[0] for v in parts),sum(v[-2] for v in parts))==expected
    return records


def replay(graphs,tables,records,selected):
    graphs=graphs.resolve()
    for cap in (37,38):
        g=graphs/f'priority-projected{cap}'
        assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
        assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,environment=build_physical_search(tables,work,'verify_twentyone_rotation_defects.cpp')
        for (kind,q,m),expected in records.items():
            if selected and (q,m)!=tuple(selected):
                continue
            cmd=[exe,graphs,str(q),str(m),'0','1']
            if kind=='oriented':
                cmd.append('--oriented')
            lines=subprocess.check_output(cmd,text=True,env=environment,cwd=work).splitlines()
            assert not any(line.startswith('Open ') for line in lines)
            parsed=[line.split() for line in lines if line.startswith('Defect ')]
            assert len(parsed)==11
            for b,row in enumerate(parsed):
                assert tuple(map(int,row[1:6:2]))==(q,m,b)
                values=list(map(int,row[11::2]))
                assert values[0]==int(row[7])*int(row[9])==sum(values[1:]) and not values[-1]
            totals=tuple(map(sum,zip(*(map(int,line[11::2]) for line in parsed))))
            assert totals==expected
            print('Replayed',kind,'defect',q,'support',m,'charts',totals[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--case',type=int,nargs=2,metavar=('DEFECT','SUPPORT'))
    parser.add_argument('--trees',action='store_true',help='recount distinct physical boards from tree shapes')
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    small=controls()
    if args.trees:
        trees(small)
    records=rows()
    if args.case and not any((q,m)==tuple(args.case) for _,q,m in records):
        parser.error('This defect and support have no completed certificate.')
    print('Complete physical rows',len(records),flush=True)
    if args.graphs:
        replay(args.graphs,args.tables,records,args.case)
