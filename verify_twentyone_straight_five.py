"""Merge every central odd five-run receipt and replay one literal word per terminal."""
from argparse import ArgumentParser
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_central_five import CONTROLS, INPUTS, JOBS, check_partition, validate, worker_source
from verify_tight_ring_small_deficits import physical
from verify_twentyone_five9_and_triple7 import even_neighbors

HERE=Path(__file__).resolve().parent
CLOUD='CLAUDE_CL-21-5-10_results.tar.xz'
PILOTS='twentyone_central_five_pilots.json'


def receipts():
    paths={CLOUD:'f92337d246d7a3c260fc6badebed24171cbd299a2fffc9435f50bf050fcb7439',
           PILOTS:'4c5c29d9ea181e0af40dc8c9f986bc77b9080eb1eab58cef953bdcc11505883d'}
    for name,digest in paths.items():assert sha256((HERE/name).read_bytes()).hexdigest()==digest
    jobs={j.name():j for j in JOBS+CONTROLS}
    saved={}
    def add(row):
        name=row['job']
        validate(jobs[name],row)
        assert not row['open_boards']
        if name in saved:
            assert all(saved[name][k]==row[k] for k in ('counts','terminals','open_boards'))
        else:saved[name]=row
    with tarfile.open(HERE/CLOUD,'r:xz') as f:
        cloud=[entry for entry in f if entry.isfile() and entry.name.startswith('shift10/central-five-receipts/') and entry.name.endswith('.json')]
        assert len(cloud)==len({entry.name for entry in cloud})==117
        for entry in cloud:
            row=json.load(f.extractfile(entry))
            assert Path(entry.name).name==row['job']+'.json'
            add(row)
    for row in json.loads((HERE/PILOTS).read_text())['receipts']:add(row)
    assert saved.keys()==jobs.keys()
    return saved


def replay_prefixes(graphs,tables,workers,selected):
    expected=receipts()
    graph=graphs.resolve()/'priority-projected37'
    for name in ('priority-projected37','priority-projected37.bin'):
        digest=sha256()
        with (graphs/name).open('rb') as f:
            for block in iter(lambda:f.read(1<<20),b''):digest.update(block)
        assert digest.hexdigest()==INPUTS[name]
    jobs=[j for j in JOBS+CONTROLS if selected is None or j.name() in selected]
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        src=folder/'odd-central-five.cpp'
        src.write_text(worker_source())
        kernel,env=build_physical_search(tables,folder,src)
        raw=''.join(' '.join(map(str,(j.u,j.v,*(v for pair in j.extra for v in pair))))+'\n' for j in jobs)
        output=subprocess.check_output([kernel,graph,str(workers)],input=raw,text=True,cwd=folder,env=env)
        pending={tuple(j.tag()):j.name() for j in jobs}
        for line in output.splitlines():
            row=line.split()
            if row[0]=='Cell':
                split=row.index('raw')
                tag=tuple(row[3:split])
                assert row[1:3]==['37','10'] and row[split::2]==['raw','masks','visits','terminals','open']
                receipt=expected[pending[tag]]
                assert list(map(int,row[split+1::2]))==receipt['counts']
                terminals={tuple(p) for p in receipt['terminals']}
            elif row[0]=='TERM':
                assert tuple(row[1:-21])==tag
                terminals.remove(tuple(map(int,row[-21:])))
            else:
                assert row[0]=='END' and tuple(row[1:])==tag and not terminals
                pending.pop(tag)
        assert not pending
    print('Replayed prefix searches',len(jobs),flush=True)


def run(emit,kernel,tables):
    check_partition()
    data=receipts()
    totals=[0]*5
    boards={}
    for j in JOBS:
        row=data[j.name()]
        totals=[a+b for a,b in zip(totals,row['counts'])]
        for i,p in enumerate(row['terminals']):boards[f'{j.name()}.{i}']=p
    assert len(boards)==len({tuple(p) for p in boards.values()})==totals[3]
    cells=sum(j.weight() for j in JOBS)
    assert totals==[6322407436800,228736,1941842171,17149,0] and cells==211
    print('Searches, direct cells, odd nonextending completions',len(JOBS),cells,cells*factorial(14)//2,flush=True)
    print('Raw masks, retained masks, prefix visits, terminals, open',*totals,flush=True)
    if emit:
        emit.write_text(''.join(' '.join(map(str,(key,21,37,*p)))+'\n' for key,p in boards.items()))
        return
    if kernel:
        encoded=[]
        count={}
        for i,j in enumerate(JOBS):
            terms=data[j.name()]['terminals']
            if not terms:continue
            count[i]=len(terms)
            encoded.extend(' '.join(map(str,(i,*p))) for p in terms)
        output=subprocess.check_output([kernel,HERE/'shortened_grid_profiles.txt',tables,'37'],
                                       input='\n'.join(encoded)+'\n',text=True)
        methods=[0]*6
        for line in output.splitlines():
            if not line.startswith('Root '):
                assert not line.startswith('Open ')
                continue
            _,i,*raw=line.split()
            row=list(map(int,raw))
            assert len(row)==6 and min(row)>=0 and sum(row)==count.pop(int(i))
            methods=[x+y for x,y in zip(methods,row)]
        assert not count and methods==[0,16794,350,5,0,0]
        print('Independent physical chart methods',methods)
    lengths=Counter()
    for line in decompress((HERE/'twentyone_straight_five_terminal_words.txt.gz').read_bytes()).decode().splitlines():
        key,*moves=line.split()
        word=list(map(int,moves))
        assert len(word)<=37 and len(word)%2==1
        physical(boards.pop(key),word)
        lengths[len(word)]+=1
    assert not boards
    assert lengths=={33:29,35:1981,37:15139}
    print('Literal physical words by length',sorted(lengths.items()),'turns',sum(k*v for k,v in lengths.items()))
    counts,one,lower=even_neighbors(10,10)
    assert counts==[(105,105),(167,22),(315,87),(378,0),(441,0)]
    assert (one,lower)==(340947322619904000,5164672286931696000)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--emit',type=Path,help='Write the exact labeled terminal list as a word-search input.')
    p.add_argument('--kernel',type=Path,help='Independently replay every labeled terminal with the compiled walk verifier.')
    p.add_argument('--tables',type=Path,help='Directory of authenticated physical prices used by the walk verifier.')
    p.add_argument('--graphs',type=Path,help='Recompute the prefix searches from the authenticated signed graph.')
    p.add_argument('--job',action='append',choices=[j.name() for j in JOBS+CONTROLS],help='Limit the prefix replay to a specified job. Repeatable.')
    p.add_argument('--workers',type=int,default=1)
    args=p.parse_args()
    if bool(args.kernel or args.graphs)!=bool(args.tables):p.error('Pass --tables with --kernel or --graphs.')
    if args.job and not args.graphs:p.error('--job requires --graphs.')
    if args.workers<1:p.error('Use at least one worker.')
    run(args.emit,args.kernel.resolve() if args.kernel else None,args.tables)
    if args.graphs:replay_prefixes(args.graphs,args.tables,args.workers,args.job)
