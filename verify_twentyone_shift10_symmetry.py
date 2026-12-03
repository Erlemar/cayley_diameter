"""Run and verify the reflection-reduced 21-site four-run search from the compute bundle."""
import argparse
from collections import namedtuple
import json
from math import factorial
import os
from pathlib import Path
import re
import subprocess

if (Path(__file__).resolve().parent/'dispatch.py').is_file():
    import dispatch as base
else:
    import verify_twentyone_shift10_batch as base

N = 21
MANIFEST = 'e1b9d6e7e8e42a97c547b83478e4e099736817adb43f2aba9b50558d0366f9e2'
HERE = Path(__file__).resolve().parent
Job = namedtuple('Job', 'name x rank site weight')
ROW = re.compile(r'Three 38 10 4 (\d+) (\d+) (\d+) raw (\d+) masks (\d+) visits (\d+) terminals (\d+) open (\d+)')
EXTERIOR = sorted(set(range(N))-set(range(10,14)))
INTERIOR_CELLS = sorted(set(EXTERIOR)-{9,14})
JOBS = [Job(f'corner-09-{y:02d}',9,20,y,1) for y in EXTERIOR if y!=9]
for a in INTERIOR_CELLS:
    for b in INTERIOR_CELLS:
        if a<=b:
            JOBS.append(Job(f'mirror-{a:02d}-{b:02d}',a,(13-b)%N,9,1 if a==b else 2))
assert len(JOBS)==136 and 31+sum(j.weight for j in JOBS)==272
assert (31+sum(j.weight for j in JOBS))*factorial(15)//2==factorial(17)//2


def reflected_inverse(board):
    inverse = [0]*len(board)
    for r,site in enumerate(board):
        inverse[site]=r
    return [(13-inverse[(13-i)%N])%N for i in range(N)]


def representative(board):
    if board[4]==14 or board[20]==9:
        return 'five',board
    a=board[4]
    b=(13-board.index(9))%N
    if a==9:
        assert b==9
        return f'corner-09-{board[20]:02d}',board
    assert a in INTERIOR_CELLS and b in INTERIOR_CELLS
    if b<a:
        board=reflected_inverse(board)
        a,b=b,a
    return f'mirror-{a:02d}-{b:02d}',board


def version():
    return MANIFEST+':'+base.digest(Path(__file__).resolve())


def validate(job, counts, boards):
    assert len(counts)==5 and all(type(i) is int and i>=0 for i in counts)
    raw,masks,visits,terminals,opened=counts
    assert masks<=raw and opened==len(boards)<=terminals<=visits
    assert len({tuple(p) for p in boards})==len(boards)
    for p in boards:
        assert base.valid_board(p,(job.x,p[20])) and p[job.rank]==job.site
        label,board=representative(p)
        assert label==job.name and board==p


def read(out,job):
    row=json.loads((out/(job.name+'.json')).read_text())
    assert row['version']==version() and row['job']==job.name
    validate(job,row['counts'],row['open_boards'])
    return row


def save(out,job,counts,boards):
    validate(job,counts,boards)
    row=dict(version=version(),job=job.name,counts=counts,open_boards=boards)
    base.atomic_write(out/(job.name+'.json'),json.dumps(row)+'\n')


def run(work,out,direct,jobs):
    assert base.digest(HERE/'MANIFEST.sha256')==MANIFEST and (work/'ready').read_text().strip()==MANIFEST
    out.mkdir(exist_ok=True,parents=True)
    pending=[]
    for j in jobs:
        if (out/(j.name+'.json')).exists():
            read(out,j)
        elif j.rank==20 and (f:=base.receipt_path(direct,(j.x,j.site))).is_file():
            row=base.validate(json.loads(f.read_text()),(j.x,j.site),MANIFEST)
            save(out,j,row['counts'],row['open_boards'])
        else:
            pending.append(j)
    if not pending:
        return
    argv=[work/'worker','38',work/'priority-projected38','4','1','1','--four-boundary-domains']
    env=dict(os.environ,WRAPPED4_TABLES=str(work))
    with subprocess.Popen(argv,cwd=work,env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as proc:
        try:
            for j in pending:
                proc.stdin.write(f'10 4 {(j.x-4)%N} {j.rank} {(j.site-j.rank)%N}\n')
            proc.stdin.close()
            i=0
            boards=[]
            for line in proc.stdout:
                if line.startswith('OPEN '):
                    boards.append(list(map(int,line.split()[1:])))
                    continue
                match=ROW.fullmatch(line.strip())
                if not match or i>=len(pending):
                    raise ValueError('Unexpected native output: '+line)
                dx,rank,offset,*counts=map(int,match.groups())
                j=pending[i]
                assert ((4+dx)%N,rank,(rank+offset)%N)==(j.x,j.rank,j.site)
                save(out,j,counts,boards)
                print('Finished',j.name,'prefixes',counts[2],'unpriced',counts[-1],flush=True)
                i+=1
                boards=[]
            if proc.wait() or i!=len(pending) or boards:
                raise RuntimeError('Incomplete native output')
        except BaseException:
            proc.kill()
            raise


def merge(out,words):
    done=[j for j in JOBS if (out/(j.name+'.json')).is_file()]
    rows=[read(out,j) for j in done]
    unresolved={tuple(p) for row in rows for p in row['open_boards']}
    if words:
        for line in words.read_text().splitlines():
            row=json.loads(line)
            p=list(row['board'])
            key=tuple(p)
            assert key in unresolved and len(row['word'])<=38
            for move in row['word']:
                assert type(move) is int and 1<=abs(move)<=N
                sites=[(abs(move)-1+j)%N for j in range(4)]
                old=[p[x] for x in sites]
                for j,x in enumerate(sites):
                    p[x]=old[(j+(1 if move>0 else -1))%4]
            assert p==list(range(N))
            unresolved.remove(key)
    print('Completed',len(done),'of',len(JOBS),'searches. The five-run theorem supplies 31 cells.')
    print('Combined cell weight',31+sum(j.weight for j in done),'of 272. Unpriced representatives',len(unresolved))
    if len(done)!=len(JOBS) or unresolved:
        print('Pending:',[j.name for j in JOBS if j not in done])
        return 2
    print('All',factorial(17)//2,'even completions meet 38.')
    return 0


def check_partition():
    from random import Random
    rng=Random(211026)
    found=set()
    def complete(pins):
        pins={**dict(enumerate(range(10,14))),**pins}
        left=sorted(set(range(N))-set(pins))
        sites=sorted(set(range(N))-set(pins.values()))
        rng.shuffle(sites)
        p=[0]*N
        for r,x in (*pins.items(),*zip(left,sites)):
            p[r]=x
        if sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2:
            i,k=left[:2]
            p[i],p[k]=p[k],p[i]
        assert base.valid_board(p,(p[4],p[20]))
        return p
    for j in JOBS:
        for _ in range(12):
            p=complete({4:j.x,j.rank:j.site})
            assert representative(p)==(j.name,p)
            q=reflected_inverse(p)
            assert reflected_inverse(q)==p and base.valid_board(q,(q[4],q[20]))
            lab,rep=representative(q)
            if j.rank!=20:
                assert lab==j.name
                if j.weight==2:
                    assert rep==p
            else:
                assert lab.startswith('corner-09-')
            found.add(j.name)
    for x,y in base.CELLS:
        for _ in range(12):
            p=complete({4:x,20:y})
            lab,rep=representative(p)
            assert (lab=='five')==(x==14 or y==9)
            if lab!='five':
                j=next(j for j in JOBS if j.name==lab)
                assert rep[4]==j.x and rep[j.rank]==j.site
    assert found=={j.name for j in JOBS}
    print('Verified 136 representatives and 272 direct cell controls on 4,896 labeled even boards.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,default=HERE/'work')
    ap.add_argument('--out',type=Path,default=HERE/'mirror-receipts')
    ap.add_argument('--direct',type=Path,default=HERE/'receipts')
    sub=ap.add_subparsers(dest='mode',required=True)
    sub.add_parser('check')
    sj=sub.add_parser('run')
    sj.add_argument('--shard',type=int,default=0)
    sj.add_argument('--shards',type=int,default=1)
    sj.add_argument('--job',choices=[j.name for j in JOBS])
    sub.add_parser('merge').add_argument('--words',type=Path)
    args=ap.parse_args()
    if args.mode=='check':
        check_partition()
    elif args.mode=='run':
        if not 0<=args.shard<args.shards:
            ap.error('Invalid shard')
        jobs=[j for j in JOBS if j.name==args.job] if args.job else JOBS[args.shard::args.shards]
        run(args.work.resolve(),args.out.resolve(),args.direct.resolve(),jobs)
    else:
        raise SystemExit(merge(args.out.resolve(),args.words))
