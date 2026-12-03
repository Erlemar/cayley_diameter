"""Reconcile marked-window counts with the exhaustively closed five-run endpoint placements."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

from verify_twentyone_agreeing_run import build_physical_search


PROJECT=Path(__file__).resolve().parent
CELLS=PROJECT/'twentyone_five_boundary_counts.tsv'
PROOFS=PROJECT/'twentyone_five_boundary_certificates.tsv'
PROOF_DIGEST='ffc699cec3f05d29da821d7492579ab54bd6ee87abca86ec0f579fe7402c3c6e'
REMAINING={9: 0, 10: 0}
OPTIONS={'basic':'--five-boundary','inverse':'--five-boundary-inverse','prefixes':'--five-boundary-prefixes',
         'root':'--five-boundary-root','domains':'--five-boundary-domains'}
SIX_CELLS=PROJECT/'twentyone_six_boundary_counts.tsv'
SIX_PROOFS=PROJECT/'twentyone_six_boundary_certificates.tsv'
SIX_PROOF_DIGEST='a2d35314faa391d7100a16f7477357a9f333da971f6efc3d04655ddd902c1c96'


def read():
    assert sha256(CELLS.read_bytes()).hexdigest()=='64dabfec176f5b2a536f01ffc2d28f9cbe2823b5844083804f5ab2a548ba2529'
    assert sha256(PROOFS.read_bytes()).hexdigest()==PROOF_DIGEST
    cells={}
    for row in CELLS.read_text().splitlines()[1:]:
        d,a,b,c=map(int,row.split())
        assert d in (9,10) and c>0 and (d,a,b) not in cells
        assert all(0<=x<21 and (5+x)%21 not in range(d,d+5) for x in (a,b))
        cells[d,a,b]=c
    assert all(cells[d,b,a]==c for (d,a,b),c in cells.items())
    assert [sum(v for (z,_,_),v in cells.items() if z==d) for d in (9,10)]==[659483666112,1221823968800]
    proofs={}
    for row in PROOFS.read_text().splitlines()[1:]:
        d,a,b,method,*stats=row.split()
        key=tuple(map(int,(d,a,b)))
        d,a,b=key
        assert d in (9,10) and 0<=a<21 and (b==-1 or a<=b<21)
        assert method in OPTIONS and key not in proofs and len(stats)==4
        assert (5+a)%21 not in range(d,d+5)
        if b>=0:
            assert (5+b)%21 not in range(d,d+5) and (d-1-b)%21!=5
        proofs[key]=(method,tuple(map(int,stats)))
    remaining={}
    for d in (9,10):
        placements={a for a in range(21) if (5+a)%21 not in range(d,d+5)}
        assert len(placements)==16 and all((d,a,-1) in proofs for a in placements)
        eligible={(a,b):v for (z,a,b),v in cells.items() if z==d and
                  (d,a,-1) not in proofs and (d,b,-1) not in proofs and (d,min(a,b),max(a,b)) not in proofs}
        remaining[d]=sum(eligible.values())
        print('Run displacement',d,'unresolved reflected endpoint pairs',
              sum(a<=b for a,b in eligible),'candidate upper count',remaining[d],flush=True)
    print('Five-run branch upper count',42*sum(remaining.values()),'certified placements',len(proofs),flush=True)
    singles=[stats for (_,_,b),(_,stats) in proofs.items() if b==-1]
    assert (len(singles),sum(r[2] for r in singles),sum(r[3] for r in singles))==(32,512480827,0)
    assert remaining==REMAINING
    return cells,proofs,remaining


def replay_windows(graphs,work,cells):
    program=work/'five-window-counts'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                    PROJECT/'verify_twentyone_five_run_windows.cpp','-o',program],check=True)
    rows=subprocess.check_output([program,graphs],text=True).splitlines()
    assert rows[0]=='Eight-label joint control 26030 of 40320'
    actual=[tuple(map(int,s.split()[1:])) for s in rows if s.startswith('Cell ')]
    assert len(actual)==len(cells) and {(d,a,b):v for d,a,b,v in actual}==cells
    print('Native replay matched all',len(cells),'nonzero even window counts.',flush=True)

def six_windows(graphs,work):
    assert sha256(SIX_CELLS.read_bytes()).hexdigest()=='5e8a69bdf1c6e9b152f1006ec498f3f413d7d06751ca61ce3a2fab56d69cd8fb'
    rows=[tuple(map(int,line.split())) for line in SIX_CELLS.read_text().splitlines()[1:]]
    cells={(k,d,a,b):c for k,d,a,b,c in rows}
    assert len(cells)==len(rows)==788
    assert all(c>0 and cells[k,d,b,a]==c for (k,d,a,b),c in cells.items())
    totals=[sum(v for (k,d,_,_),v in cells.items() if (k,d)==(w,r)) for w in (6,8) for r in (9,10)]
    assert totals==[237874335058,381000366380,231387846246,374914600116]
    assert sha256(SIX_PROOFS.read_bytes()).hexdigest()==SIX_PROOF_DIGEST
    proofs={}
    for row in SIX_PROOFS.read_text().splitlines()[1:]:
        d,a,b,mode,*stats=row.split()
        key=tuple(map(int,(d,a,b)))
        assert key not in proofs and mode in ('domains','root') and len(stats)==4
        d,a,b=key
        assert d in (9,10) and 0<=a<21 and (6+a)%21 not in range(d,d+6)
        if b!=-1:
            assert a<=b<21 and (6+b)%21 not in range(d,d+6) and (d-1-b)%21!=6
        proofs[key]=mode,tuple(map(int,stats))
    arcs=[{(o+i)%21 for i in range(8)} for o in range(21)]
    remaining={}
    for d in (9,10):
        subtotal=0
        for (k,shift,a,b),amount in cells.items():
            if k!=6 or shift!=d or d in (a,b):continue  # A seventh agreeing rank.
            if (d,a,-1) in proofs or (d,b,-1) in proofs or (d,min(a,b),max(a,b)) in proofs:continue
            arrows={i:d+i for i in range(6)}
            arrows[6]=(6+a)%21
            r=(d-1-b)%21
            assert r not in arrows or arrows[r]==d-1
            arrows[r]=d-1
            if set(arrows) in arcs and set(arrows.values()) in arcs:continue  # Eight-site interval theorem.
            subtotal+=amount
        remaining[d]=min(subtotal,totals[2+(d==10)])
    print('Odd six-run branch',remaining,'global bound',42*sum(remaining.values()),flush=True)
    if graphs is None:return proofs,remaining
    native=work/'six-window-counts'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                    PROJECT/'verify_twentyone_five_run_windows.cpp','-o',native],check=True)
    for w,option in ((6,'--odd-six'),(8,'--odd-six-eight')):
        raw=subprocess.check_output([native,graphs,option],text=True).splitlines()
        assert raw[:2]==['Eight-label joint control 26030 of 40320','Unequal halves joint control 25986 of 40320']
        found=[(w,*map(int,line.split()[1:])) for line in raw if line.startswith('Cell ')]
        assert found==[row for row in rows if row[0]==w]
        print('Matched',len(found),'odd cells at',w,'windows per direction.',flush=True)
    return proofs,remaining


def replay_proofs(graphs,tables,work,proofs,workers,sample,width=5):
    program,env=build_physical_search(tables,work,'verify_twentyone_two_runs.cpp')
    batches=defaultdict(list)
    for (d,a,b),(method,stats) in proofs.items():
        batches[method,b>=0].append((d,a,b,stats))
    def verify(job):
        method,double,rows=job
        cap=43-width
        cmd=[program,str(cap),graphs/f'priority-projected{cap}',str(width),'1']
        if double:cmd.append('1')
        cmd.append(OPTIONS[method] if width==5 else '--six-boundary-'+method)
        cases=[]
        for d,a,b,_ in rows:
            fields=[d,width,a]
            if double:fields.extend([(d-1-b)%21,b])
            cases.append(' '.join(map(str,fields)))
        result=subprocess.run(cmd,cwd=work,env=env,input='\n'.join(cases)+'\n',text=True,
                              stdout=subprocess.PIPE,check=True)
        logs=[row.split() for row in result.stdout.splitlines() if row.startswith(('Pair ','Three '))]
        assert len(logs)==len(rows)
        for line,(d,a,b,expected) in zip(logs,rows):
            start=line.index('raw')
            fields=list(map(int,line[1:start]))
            want=[cap,d,width,a]+([(d-1-b)%21,b] if double else [])
            assert fields==want and tuple(map(int,line[start+1::2]))==expected
        print('Replayed',len(rows),'placements with',method,'and',2 if double else 1,'endpoint marks.',flush=True)
    jobs=[]
    for (method,double),rows in batches.items():
        if sample:
            rows=[min(rows,key=lambda row:row[3][2])]
        for i in range(min(workers,len(rows))):
            jobs.append((method,double,rows[i::workers]))
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(verify,jobs))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path,metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables',type=Path,metavar='PHYSICAL_TABLE_DIRECTORY')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--sample',action='store_true',help='replay one physical placement per search method and arity')
    parser.add_argument('--direct-five',action='store_true',help='use only the 32 exhaustive single-endpoint searches for the even theorem')
    parser.add_argument('--odd-six',action='store_true',help='also verify the two odd six-run window counts')
    args=parser.parse_args()
    if args.workers<1 or (args.tables and not args.graphs) or (args.sample and not args.tables):
        parser.error('Use a positive worker count, --graphs with --tables, and --tables with --sample.')
    cells,proofs,_=read()
    if args.odd_six:
        with TemporaryDirectory() as tmp:
            work=Path(tmp)
            six_proofs,_=six_windows(args.graphs.resolve() if args.graphs else None,work)
            if args.tables:
                replay_proofs(args.graphs.resolve(),args.tables,work,six_proofs,args.workers,args.sample,6)
    if args.graphs:
        with TemporaryDirectory() as tmp:
            work=Path(tmp)
            graphs=args.graphs.resolve()
            if not args.direct_five:
                replay_windows(graphs,work,cells)
            if args.tables:
                if args.direct_five:proofs={key:value for key,value in proofs.items() if key[2]==-1}
                replay_proofs(graphs,args.tables,work,proofs,args.workers,args.sample)
