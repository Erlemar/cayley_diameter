"""Rebuild the signed 21-site adjacent balls about an arbitrary reflection."""
from argparse import ArgumentParser
from collections import defaultdict
from math import comb, factorial
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_reflection_energy import adjacent_bfs
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS
from wrapped4_layers import layer_counts


LEDGER = Path(__file__).with_name('twentyone_reflection_radii.tsv')
EDGE_HASH = {37:'30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5',
             38:'4deccf2e52442648951e813740170fef9246b84c8a8b79b9d384a433a73e037a'}
ROOT = re.compile(r'Radius (\d+) quotient (\d+) possible (\d+)')
RESTORE = re.compile(r'Restore (\d+) splits (\d+) joined (\d+) marked (\d+) inside (\d+) charts (\d+) open (\d+)')


def small_controls():
    n,h=7,3
    center=tuple((h-1-i)%n for i in range(n))
    def parts(p):
        return tuple(0 if v<h else 1 if v==h else 2 if v<n-1 else 3 for v in p)
    colors=adjacent_bfs(parts(center))
    labeled=adjacent_bfs(center)
    internal=[]
    for color in (0,2):
        start=tuple(v for v in center if parts((v,))==(color,))
        layers=[adjacent_bfs(start[j:]+start[:j]) for j in range(len(start))]
        internal.append({p:min(d[p] for d in layers) for p in layers[0]})
    nearest=defaultdict(lambda: factorial(n))
    for p,dist in labeled.items():
        q=parts(p)
        needed=sum(layer[tuple(v for i,v in enumerate(p) if q[i]==color)]
                   for color,layer in zip((0,2),internal))
        assert colors[q]+needed<=dist
        nearest[q]=min(nearest[q],dist)
    assert dict(nearest)==colors and len(colors)==factorial(n)//(factorial(h)*factorial(h-1))
    print('Direct labeled and colored seven-site BFS controls',len(labeled),len(colors),flush=True)


def read_claims():
    records={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        cap,k,d,*record=map(int,line.split())
        assert len(record)==7 and record[-1]==0 and all(x>=0 for x in record)
        layers=records.setdefault((cap,k),{})
        assert d not in layers
        layers[d]=tuple(record)
    distribution=layer_counts(21)
    populations={(37,35):818704806517182,(37,37):1996901772679312,
                 (38,40):7016432831928092,(38,42):15394284609701614,
                 (38,44):32428603539114754}
    for (cap,k),layers in records.items():
        assert set(layers)==set(range(k+1)) and sum(row[0] for row in layers.values())<=comb(21,10)*110
        per_center=sum(distribution[110-j] for j in range(cap%2,k+1,2))
        assert per_center==populations[cap,k]
        print('Signed cap, radius, population about one reflection',cap,k,per_center,flush=True)
    assert set(records)==set(populations)
    return records


def replay(graphs,tables,claims,sign,radius=None):
    graphs=graphs.resolve()
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        quotient=work/'quotient'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        Path(__file__).with_suffix('.cpp'),'-o',quotient],check=True)
        restore,env=build_physical_search(tables,work,'verify_twentyone_reflection_orders.cpp')
        for (cap,k),layers in claims.items():
            if sign and sign!=cap:continue
            if radius and radius!=k:continue
            graph=graphs/f'priority-projected{cap}'
            assert (file_hash(graph),file_hash(Path(str(graph)+'.bin')))==GRAPH_DIGESTS[cap]
            assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASH[cap]
            candidates=work/'candidates'
            out=subprocess.check_output([quotient,str(cap),graph,str(k),candidates],text=True)
            observed=[tuple(map(int,ROOT.fullmatch(x).groups())) for x in out.splitlines()]
            assert observed==[(d,*layers[d][:2]) for d in range(k+1)]
            low=next(d for d in range(k+1) if layers[d][1])
            command=[restore,graphs,str(cap),str(k),str(low),candidates]
            if (cap,k) in ((37,37),(38,42),(38,44)):command.append('--endpoints')
            result=subprocess.check_output(command,cwd=work,env=env,text=True)
            assert not any(x.startswith('Unpriced') for x in result.splitlines())
            restored=[tuple(map(int,RESTORE.fullmatch(x).groups())) for x in result.splitlines() if x.startswith('Restore ')]
            assert restored==[(d,*layers[d][1:]) for d in range(low,k+1)]
            print('All quotient and restoration rows reproduced for cap and radius',cap,k,flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--cap',type=int,choices=(37,38))
    parser.add_argument('--radius',type=int,choices=(35,37,40,42,44))
    a=parser.parse_args()
    if not __debug__ or bool(a.graphs)!=bool(a.tables):parser.error('Enable assertions and supply both physical directories together.')
    small_controls()
    records=read_claims()
    if a.radius and not any(k==a.radius and (not a.cap or cap==a.cap) for cap,k in records):
        parser.error('The selected radius has no certificate at this cap.')
    if a.graphs:replay(a.graphs,a.tables,records,a.cap,a.radius)
