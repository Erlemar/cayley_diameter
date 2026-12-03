"""Reproduce the 21-site physical upper bound at every rotation of defects six through eight."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_twentyone_adjacent_layers import noninvolution_counts, support_orbits
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS
from wrapped4_layers import arc_steps

# The columns partition all eleven shifts of all support and rank-order representatives.
# Tests, high adjacent layer, runs, neighbors, travel, marked windows, final charts, open.
CLAIMS={
    6:(196904400,35800800,124134288,0,18528239,18440706,367,0),
    7:(2707070850,492194700,1448613314,0,298723066,461179493,6360277,0),
    8:(20582734898,3742315436,10342933040,5661559088,630415044,205091429,420861,0),
}
EDGE_HASHES={37:'30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5',
             38:'4deccf2e52442648951e813740170fef9246b84c8a8b79b9d384a433a73e037a'}
POP=(1,210,14630,510720,10790955,154258986,1607247354,12878056512,82640707632)


def census():
    def counts(n,cap):
        states=Counter({(0,0,0):1})
        totals=Counter()
        for m in range(min(n,2*cap)+1):
            for (height,lower,q),mult in states.items():
                if height==0:totals[q]+=comb(n,m)*mult
            states=arc_steps(states,cap)
        return tuple(totals[q] for q in range(cap+1))
    for n in range(3,9):
        actual=Counter(q_value(p) for p in permutations(range(n)))
        assert counts(n,8)==tuple(actual[q] for q in range(9))
    assert counts(21,8)==POP
    print('Distinct physical boards through relative defect eight:',21*sum(POP),flush=True)
    for q in CLAIMS:
        orders=noninvolution_counts(q)
        total=11*sum(orders[m]*((support_orbits(21,m)+comb(10,m//2))//2) for m in range(10,2*q))
        assert total==CLAIMS[q][0]==sum(CLAIMS[q][1:])
        print('Relative defect',q,'distinct boards',21*POP[q],'representative tests',total,flush=True)


def check_rows(output,q,m,shards):
    rows=[line.split() for line in output.splitlines() if line.startswith('Defect ')]
    assert len(rows)==11 and 'Open ' not in output
    profiles=noninvolution_counts(q)
    supports=(support_orbits(21,m)+comb(10,m//2))//2
    selected=(supports+shards-1)//shards
    totals=[0]*8
    for b,row in enumerate(rows):
        assert row[::2]==['Defect','support','shift','orders','bracelets','tests','layers','runs',
                           'neighbors','travel','windows','charts','open']
        assert list(map(int,row[1:10:2]))==[q,m,b,profiles[m],supports]
        values=list(map(int,row[11::2]))
        assert values[0]==sum(values[1:7])==profiles[m]*selected and values[7]==0
        assert values[1]==(values[0] if b*(21-b)-q>=100 else 0)
        if q!=8:assert values[3]==0
        totals=[x+y for x,y in zip(totals,values)]
    return tuple(totals)


def replay(graphs,tables,selected,workers,sample):
    for cap in {38-q%2 for q in selected}:
        path=graphs/f'priority-projected{cap}'
        assert (file_hash(path),file_hash(Path(str(path)+'.bin')))==GRAPH_DIGESTS[cap]
        assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
    with TemporaryDirectory() as td:
        work=Path(td)
        exe,env=build_physical_search(tables,work,'verify_twentyone_rotation_defects.cpp')
        shards=251 if sample else 1
        def job(key):
            q,m=key
            out=subprocess.check_output([exe,graphs.resolve(),str(q),str(m),'0',str(shards)],
                                        cwd=work,env=env,text=True)
            return check_rows(out,q,m,shards)
        for q in selected:
            with ThreadPoolExecutor(workers) as pool:
                parts=list(pool.map(job,((q,m) for m in range(10,2*q))))
            totals=tuple(map(sum,zip(*parts)))
            if not sample:assert totals==CLAIMS[q]
            print('Physical replay, defect',q,'shards',shards,'counts',totals,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--graphs',type=Path)
    p.add_argument('--tables',type=Path)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--defect',type=int,choices=tuple(CLAIMS))
    p.add_argument('--sample',action='store_true')
    a=p.parse_args()
    if not __debug__ or a.workers<1 or bool(a.graphs)!=bool(a.tables):p.error('Enable assertions and supply both physical directories together.')
    census()
    if a.graphs:replay(a.graphs,a.tables,[a.defect] if a.defect else list(CLAIMS),a.workers,a.sample)
