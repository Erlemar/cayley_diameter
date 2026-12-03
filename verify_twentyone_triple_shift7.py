"""Distribute the even 21-site triple at displacement seven over its 136 remaining cells."""
import argparse
from collections import namedtuple
import json
from math import factorial
import os
from pathlib import Path
from random import Random
import shlex
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
if (HERE / 'dispatch.py').is_file():
    import dispatch as base
    WORKER = HERE / 'triple7_worker.cpp'
else:
    import verify_twentyone_shift10_batch as base
    WORKER = HERE / 'verify_twentyone_two_runs.cpp'

N = 21
MANIFEST = 'e1b9d6e7e8e42a97c547b83478e4e099736817adb43f2aba9b50558d0366f9e2'
D = 7
LAST = D + 2
BEFORE = D - 1
AFTER = D + 3
EXTERIOR = sorted(set(range(N)) - set(range(D,AFTER)))
GENERIC = sorted(set(EXTERIOR) - {BEFORE,AFTER})
Job = namedtuple('Job', 'name x rank site weight')
JOBS = [Job(f'mirror-{x:02d}-{y:02d}', x, (LAST-y) % N, BEFORE, 1 if x == y else 2)
        for x in GENERIC for y in GENERIC if x <= y]
CONTROLS = [Job('extending-control', AFTER, 20, BEFORE, 1),
            Job('corner-control', BEFORE, 20, 0, 1)]


def version():
    return ':'.join((MANIFEST, base.digest(WORKER), base.digest(Path(__file__))))


def reflect_inverse(p):
    return [(LAST-p.index((LAST-i) % N)) % N for i in range(N)]


def cell(p):
    u, v = p[3], (LAST-p.index(BEFORE)) % N
    if u == AFTER or v == AFTER:
        return 'four'
    if u == BEFORE:
        assert v == BEFORE
        return 'corner'
    return f'mirror-{min(u,v):02d}-{max(u,v):02d}'


def check_partition():
    rng = Random(210306)
    def complete(pins):
        known = {0:D, 1:D+1, 2:LAST, **pins}
        ranks = sorted(set(range(N))-known.keys())
        sites = sorted(set(range(N))-set(known.values()))
        rng.shuffle(sites)
        p = [0]*N
        for r, s in [*known.items(), *zip(ranks,sites)]:
            p[r] = s
        if sum(y < x for i,x in enumerate(p) for y in p[i+1:]) % 2:
            i,j = ranks[:2]
            p[i],p[j] = p[j],p[i]
        return p
    names = {j.name for j in JOBS}
    assert len(names) == len(JOBS) == 136
    assert 50 + sum(j.weight for j in JOBS) == 306
    assert 306*factorial(16)//2 == factorial(18)//2
    for j in JOBS:
        p = complete({3:j.x, j.rank:j.site})
        q = reflect_inverse(p)
        assert q[:3] == p[:3] == [D,D+1,LAST] and reflect_inverse(q) == p
        assert cell(p) == j.name
        assert cell(q) == j.name
    extending = corners = 0
    for x in EXTERIOR:
        for y in EXTERIOR:
            if x == y:
                continue
            p = complete({3:x,20:y})
            key = cell(p)
            assert (key == 'four') == (x == AFTER or y == BEFORE)
            assert (key == 'corner') == (x == BEFORE)
            assert key in ('four','corner') or key in names
            extending += key == 'four'
            corners += key == 'corner'
    assert (extending,corners) == (33,17)
    # Rank positions in the corner. One turn on sites 6..9 gives
    # an odd straight four at displacement six, covered by (671).
    assert [BEFORE+(x-BEFORE-1)%4 for x in [D,D+1,LAST,BEFORE]] == list(range(BEFORE,AFTER))
    print('Verified 136 representatives, 33 extensions and 17 corner cells, weighted total 306.',flush=True)


def prepare(bundle, work):
    assert base.digest(bundle/'MANIFEST.sha256') == MANIFEST
    assert (work/'ready').read_text().strip() == MANIFEST, 'Use the prepared CL-21-10 work directory'
    manifest = base.read_hashes(bundle/'MANIFEST.sha256')
    for name, expected in manifest.items():
        if name.startswith('src/'):
            assert base.digest(bundle/name) == expected, name
        elif name.startswith('inputs/'):
            assert base.digest(work/Path(name).name) == expected, name
    src = bundle/'src'
    with TemporaryDirectory(dir=work) as tmp:
        binary = Path(tmp)/'worker'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')), '-O3', '-std=c++17', '-pthread',
                        '-I'+str(src), WORKER, src/'signed-hall-screen.cpp', src/'signed-hall-terminal.cpp',
                        '-o',binary], check=True)
        os.replace(binary,work/'triple7-worker')
    base.atomic_write(work/'triple7-ready',version()+'\n')


def validate(job, row):
    assert row['version'] == version() and row['job'] == job.name
    counts, boards = row['counts'], row['open_boards']
    assert len(counts) == 5 and all(type(i) is int and i >= 0 for i in counts)
    raw,masks,visits,terminals,opened = counts
    assert masks <= raw and opened == len(boards) <= terminals <= visits
    assert len({tuple(p) for p in boards}) == len(boards)
    for p in boards:
        assert sorted(p) == list(range(N)) and p[:3] == [D,D+1,LAST]
        assert p[3] == job.x and p[job.rank] == job.site and cell(p) == job.name
        assert sum(y < x for i,x in enumerate(p) for y in p[i+1:]) % 2 == 0
    return row


def run(work, out, jobs):
    assert (work/'triple7-ready').read_text().strip() == version()
    out.mkdir(parents=True,exist_ok=True)
    pending = []
    for j in jobs:
        path = out/(j.name+'.json')
        if path.exists():
            validate(j,json.loads(path.read_text()))
        else:
            pending.append(j)
    if not pending:
        return
    argv = [work/'triple7-worker','38',work/'priority-projected38','3','1','1','--three-boundary-domains']
    env = dict(os.environ,WRAPPED4_TABLES=str(work))
    with subprocess.Popen(argv,cwd=work,env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as proc:
        try:
            for j in pending:
                proc.stdin.write(f'{D} 3 {(j.x-3)%N} {j.rank} {(j.site-j.rank)%N}\n')
            proc.stdin.close()
            done = 0
            boards = []
            for line in proc.stdout:
                fields = line.split()
                if fields[:1] == ['OPEN']:
                    boards.append(list(map(int,fields[1:])))
                    continue
                j = pending[done]
                expected = ['Three','38',str(D),'3',str((j.x-3)%N),str(j.rank),str((j.site-j.rank)%N)]
                assert fields[:7] == expected and fields[7::2] == ['raw','masks','visits','terminals','open']
                row = validate(j,dict(version=version(),job=j.name,
                                      counts=list(map(int,fields[8::2])),open_boards=boards))
                base.atomic_write(out/(j.name+'.json'),json.dumps(row)+'\n')
                print('Finished',j.name,'prefixes',row['counts'][2],'unpriced',len(boards),flush=True)
                done += 1
                boards = []
            assert proc.wait() == 0 and done == len(pending) and not boards
        except BaseException:
            proc.kill()
            raise


def merge(out):
    weight = 50
    pending, opened = [], 0
    for j in JOBS:
        path = out/(j.name+'.json')
        if not path.is_file():
            pending.append(j.name)
            continue
        row = validate(j,json.loads(path.read_text()))
        weight += j.weight
        opened += len(row['open_boards'])
    print('Jobs',len(JOBS)-len(pending),'of',len(JOBS),'weighted cells',weight,'of 306, unpriced',opened)
    if pending or opened:
        return 2
    assert weight == 306
    print('All',factorial(18)//2,'even completions at this fixed start meet 38.')
    return 0


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,default=HERE/'work')
    ap.add_argument('--out',type=Path,default=HERE/'triple7-receipts')
    ap.add_argument('--bundle',type=Path,default=HERE)
    sub = ap.add_subparsers(dest='mode',required=True)
    for command in ('check','prepare','control','merge'):
        sub.add_parser(command)
    sp = sub.add_parser('run')
    sp.add_argument('--shard',type=int,default=0)
    sp.add_argument('--shards',type=int,default=1)
    sp.add_argument('--job',choices=[j.name for j in JOBS])
    args = ap.parse_args()
    if args.mode == 'check':
        check_partition()
    elif args.mode == 'prepare':
        prepare(args.bundle.resolve(),args.work.resolve())
    elif args.mode == 'control':
        run(args.work.resolve(),args.out.resolve(),CONTROLS)
        for j in CONTROLS:
            control = validate(j,json.loads((args.out/(j.name+'.json')).read_text()))
            assert control['counts'][2:] == [0,0,0]
    elif args.mode == 'merge':
        raise SystemExit(merge(args.out.resolve()))
    else:
        if not 0 <= args.shard < args.shards:
            ap.error('Set 0 <= shard < shards.')
        selected = [j for j in JOBS if j.name == args.job] if args.job else JOBS[args.shard::args.shards]
        run(args.work.resolve(),args.out.resolve(),selected)
