"""Verify physical realizations and signed upper bounds on 21-site displacement histograms."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from gzip import decompress
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_histogram_determinant import controls,signed_coefficient
from verify_twentyone_surplus_histograms import layer,minimum_surplus,orbit
from verify_twentyone_surplus_neighbors import read_rows
from verify_twentyone_tight_rings import DATA,build,digest

HERE=Path(__file__).resolve().parent
N=21


def read(path):
    if path.suffix=='.gz':
        text=decompress(path.read_bytes()).decode()
    else:
        text=path.read_text()
    return [tuple(map(int,s.split())) for s in text.splitlines()]


def catalog(family):
    if family=='neighbors':
        records=read(HERE/'twentyone_surplus_neighbor_realizations.tsv')
        rows=read_rows()
        assert len(records)==len(rows)
        allrows=[]
        for j,((t,h,a,_,_),(batch,i,*v)) in enumerate(zip(rows,records)):
            assert batch==0 and i==j
            allrows.append((batch,i,t,*h,a,*v))
        prices=read(HERE/'twentyone_surplus_neighbor_prices.tsv')
    else:
        allrows=read(HERE/'twentyone_histogram_travel_counts.tsv.gz')
        prices=read(HERE/'twentyone_histogram_travel_prices.tsv')
    groups=defaultdict(list)
    seen={}
    total=defaultdict(Counter)
    for batch,i,t,*data in allrows:
        h=tuple(data[:N])
        a,visits,er,even,ec,es,orr,odd,oc,os=data[N:]
        assert i==len(groups[batch]) and h not in seen and min(orbit(h))==h
        assert min(h)>=0 and sum(h)==N and visits>0 and h[a]>0
        assert h[a]*even==N*er and h[a]*odd==N*orr
        assert 0<=es<=ec<=er<=visits and 0<=os<=oc<=orr<=visits
        assert even+odd>0 and even-odd==signed_coefficient(h)
        if family=='layers':
            assert (batch>=0)==(t==7 and max(h)<12)
        seen[h]=t
        groups[batch].append((t,h,a,(i,visits,er,even,ec,es,orr,odd,oc,os)))
        z=total[t]
        size=len(orbit(h))
        for k,x in enumerate((1,size,even*size,odd*size,ec,oc,visits)):z[k]+=x
    if family=='layers':
        earlier=set()
        for t in range(8):
            now=layer(N,t)-earlier
            assert now=={h for h,e in seen.items() if e==t}
            assert all(minimum_surplus(h)==t for h in now)
            earlier.update(now)
        assert len(earlier)==len(seen) and len(groups)==56
        assert sum(len(groups[j]) for j in groups if j>=0)==4851
        expected=(21930,918498,62242732356,62165873679,70580509,70492092,1129039314)
        assert tuple(sum(t[j] for t in total.values()) for j in range(7))==expected
    else:
        assert len(seen)==82 and sum(t[1] for t in total.values())==3381
        assert sum(t[2] for t in total.values())==11311650 and sum(t[3] for t in total.values())==9627912
    cells={}
    for batch,cap,*cols in prices:
        assert len(cols)==11 and not cols[-1] and sum(cols[5:])==cols[4]
        assert (batch,cap) not in cells and batch>=0
        col=8 if cap==37 else 4
        assert cap in (37,38) and sum(cols[:5])==N*sum(v[col] for t,h,a,v in groups[batch])
        cells[batch,cap]=tuple(cols)
    assert cells.keys()=={(b,c) for b in groups if b>=0 for c in (37,38)}
    if family=='layers':
        for cap,terminal_count in ((37,35017169),(38,8291)):
            assert sum(cols[4] for (b,c),cols in cells.items() if c==cap)==terminal_count
    for t,counts in sorted(total.items()):print('Surplus',t,*[counts[k] for k in range(7)],flush=True)
    print('Total orbits, histograms, absolute even and odd boards, cyclic even and odd representatives, visits',
          *(sum(t[j] for t in total.values()) for j in range(7)),flush=True)
    return groups,cells


def price_all(cap,graphs,tables,src,work,screen,pricer):
    terminals=work/f'terminals{cap}.tsv'
    result=subprocess.check_output([screen,str(cap),graphs,src,terminals,'--all-populations'],text=True)
    rows=[tuple(map(int,s.split())) for s in result.splitlines()]
    assert all(row[0]==cap and len(row)==7 for row in rows)
    counts=tuple(map(sum,zip(*(row[2:] for row in rows))))
    methods=[0]*6
    if not counts[-1]:
        assert terminals.stat().st_size==0
        return counts+tuple(methods)
    with (work/'prices.txt').open('w') as out, subprocess.Popen(
        [pricer,HERE/'shortened_grid_profiles.txt',tables,str(cap)],stdin=subprocess.PIPE,stdout=out,text=True,
    ) as kernel:
        processed=0
        with terminals.open() as ins:
            for line in ins:
                label,phase,board=line.split(' ',2)
                assert 0<=int(phase)<N and int(label)>0
                kernel.stdin.write(label+' '+board)
                processed+=1
        kernel.stdin.close()
        assert kernel.wait()==0 and processed==counts[-1]
    for line in (work/'prices.txt').read_text().splitlines():
        assert not line.startswith('Open ')
        if line.startswith('Root '):
            vals=tuple(map(int,line.split()[2:]))
            assert len(vals)==6
            methods=[a+b for a,b in zip(methods,vals)]
    assert sum(methods)==counts[-1] and not methods[-1]
    return counts+tuple(methods)


def verify(groups,cells,batches,graphs,tables,workers):
    physical=graphs is not None
    if physical:
        graphs,tables=graphs.resolve(),tables.resolve()
        for name,sha in DATA.items():assert digest(graphs/name)==sha
    with TemporaryDirectory() as temp:
        work=Path(temp)
        enum=build('verify_twentyone_histogram_realizations',work)
        if physical:
            screen=build('verify_twentyone_tight_destinations',work)
            pricer=build('verify_twentyone_walk_terminals',work)
        def replay(batch):
            out=work/str(batch);out.mkdir()
            src=out/'inputs.txt';boards=out/'boards.txt'
            with src.open('w') as f:
                for t,h,a,_ in groups[batch]:print(t,*h,a,21,0,file=f)
            cmd=[enum,src]
            if physical and batch>=0:cmd.append(boards)
            results=subprocess.check_output(cmd,text=True)
            got=[tuple(map(int,s.split())) for s in results.splitlines()]
            assert got==[row[3] for row in groups[batch]]
            if physical and batch>=0:
                for cap in (37,38):
                    assert price_all(cap,graphs,tables,boards,out,screen,pricer)==cells[batch,cap]
            print('Replayed batch',batch,flush=True)
        with ThreadPoolExecutor(workers) as pool:list(pool.map(replay,batches))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--family',choices=('layers','neighbors'),default='layers')
    p.add_argument('--enumerate',action='store_true',help='Regenerate exact counts with the native solver.')
    p.add_argument('--graphs',type=Path)
    p.add_argument('--tables',type=Path)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--batch',type=int)
    args=p.parse_args()
    if bool(args.graphs)!=bool(args.tables) or args.workers<1:p.error('Supply both table and graph paths, and a positive worker count.')
    controls()
    groups,cells=catalog(args.family)
    if args.batch is not None and args.batch not in groups:p.error('No such batch in this family.')
    if args.enumerate or args.graphs or args.batch is not None:
        verify(groups,cells,[args.batch] if args.batch is not None else sorted(groups),
               args.graphs,args.tables,args.workers)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
