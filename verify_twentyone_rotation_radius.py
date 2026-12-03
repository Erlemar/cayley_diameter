"""Check 21-site physical certificates for boards close to a destination rotation."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_reflection_energy import radius_bound
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_rotation_radii.tsv')


def expected_orders(limit):
    # Mahonian polynomials and the unique first indecomposable block on a line.
    all_orders=[[0]*(limit+1) for _ in range(22)]
    connected=[[0]*(limit+1) for _ in range(22)]
    all_orders[0][0]=1
    for n in range(1,22):
        for k in range(limit+1):
            all_orders[n][k]=sum(all_orders[n-1][k-j] for j in range(min(k,n-1)+1))
            connected[n][k]=all_orders[n][k]-sum(
                connected[j][a]*all_orders[n-j][k-a] for j in range(1,n) for a in range(k+1))
    rows={}
    for k in range(14,limit+1):
        count=sum(connected[w][a]*all_orders[21-w][k-a]
                  for w in range(14,22) for a in range(k+1))
        count+=sum(connected[7][a]*connected[7][b]*connected[7][k-a-b]
                   for a in range(k+1) for b in range(k-a+1))
        rows[k]=count
    return rows


def seam_types():
    # The normalized seam sets with no central-width pair have every member within 7 of zero.
    candidates=(*range(1,8),*range(14,21))
    total=0
    for k in range(len(candidates)+1):
        for subset in combinations(candidates,k):
            seams=(0,*subset)
            if any(8<=b-a<=13 for a,b in combinations(seams,2)):
                continue
            total+=1
            gaps=[(b-a)%21 or 21 for a,b in zip(seams,seams[1:]+seams[:1])]
            assert max(gaps)>=14 or gaps==[7,7,7]
    print('Normalized seam sets without an 8- through 13-site common interval',total,flush=True)


def records():
    result={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        k,*v=map(int,line.split())
        assert 14<=k<=20 and k not in result and len(v)==5 and v[-1]==0
        result[k]=tuple(v)
    expected=expected_orders(max(result))
    assert all(v[0]==expected[k] and v[0]>=v[1]+v[2] for k,v in result.items())
    for sign in (0,1):
        k=12+sign
        while k+2 in result:
            k+=2
        excluded=[]
        for rho in range(sign,101,2):
            upper=radius_bound(21,100-rho)
            if upper-(upper-sign)%2<=k:
                excluded.append(rho)
        print('Sign',sign,'adjacent radius at a rotation',k,'excluded reflected radii',excluded,flush=True)
    return result


def replay(graphs,tables,rows,selected):
    graphs=graphs.resolve()
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe,env=build_physical_search(tables,work,'verify_twentyone_rotation_radius.cpp')
        for k,v in rows.items():
            if selected and k!=selected:
                continue
            cap=38-k%2
            g=graphs/f'priority-projected{cap}'
            assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
            assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
            data=subprocess.check_output([exe,graphs,str(k)],text=True,env=env,cwd=work)
            reported=[list(map(int,s.split()[1::2])) for s in data.splitlines() if s.startswith('Cost ')]
            assert reported==[[k,*v]]
            print('Physical layer reproduced',k,'charts',v[-2],flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--cost',type=int)
    args=parser.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):
        parser.error('Enable assertions and supply both physical directories together.')
    seam_types()
    rows=records()
    if args.cost and args.cost not in rows:
        parser.error('The selected row is absent from the completed physical ledger.')
    if args.graphs:
        replay(args.graphs,args.tables,rows,args.cost)
