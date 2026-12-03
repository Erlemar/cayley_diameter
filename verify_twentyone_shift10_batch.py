"""Build, distribute and merge the 272 disjoint even 21-site shift-ten cells."""
import argparse
from hashlib import sha256
import json
from math import factorial
import os
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory


HERE = Path(__file__).resolve().parent
N = 21
SITES = [i for i in range(N) if i not in range(10, 14)]
CELLS = [(x, y) for x in SITES for y in SITES if x != y]
ROW = re.compile(r"Three 38 10 4 (\d+) 20 (\d+) raw (\d+) masks (\d+) visits (\d+) terminals (\d+) open (\d+)")
TOOLS = ('make-line-radii', 'make-ends', 'make-prefix', 'make-alternating')


def digest(path):
    h = sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def read_hashes(path):
    return {name: h for line in path.read_text().splitlines()
            for h, name in [line.split()]}


def atomic_write(path, text):
    with NamedTemporaryFile('w', dir=path.parent, delete=False) as f:
        f.write(text)
    os.replace(f.name, path)


def prepare(work, reuse):
    if not __debug__:
        raise ValueError('Run Python with assertions enabled')
    for name, expected in read_hashes(HERE/'MANIFEST.sha256').items():
        assert digest(HERE/name) == expected, name
    src = HERE/'src'
    work.mkdir(exist_ok=True, parents=True)
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    for name in (*TOOLS, 'worker'):
        sources = [src/(name+'.cpp')] if name != 'worker' else [
            src/'verify_twentyone_two_runs.cpp', src/'signed-hall-screen.cpp', src/'signed-hall-terminal.cpp']
        subprocess.run([*compiler, '-O3', '-std=c++17', '-pthread', '-I'+str(src),
                        *sources, '-o', work/name], check=True)
    for f in (HERE/'inputs').iterdir():
        target = work/f.name
        if not target.exists():
            if target.is_symlink():
                target.unlink()
            target.symlink_to(f)
        assert digest(target) == digest(f), f.name
    published = read_hashes(HERE/'TABLES.sha256')
    for width in range(9, 13):
        names = [f'w4marked{width}ends.txt', f'w4prefix-prices-{width}.bin', f'alternating{width}.bin']
        if width == 12:
            names += [f'w4_packet_radius_{j}.bin' for j in range(7)]
        if all((work/s).is_file() and digest(work/s) == published[s] for s in names):
            continue
        if reuse and all((reuse/s).is_file() and digest(reuse/s) == published[s] for s in names):
            for s in names:
                target = work/s
                if target.resolve() == (reuse/s).resolve():
                    continue
                link = work/(s+'.install')
                if link.is_symlink():
                    link.unlink()
                link.symlink_to(reuse/s)
                os.replace(link, target)
        else:
            # Build one width in isolation so an interrupted generation can be retried.
            with TemporaryDirectory(dir=work) as tmp:
                temp = Path(tmp)
                subprocess.run([work/TOOLS[0], str(width)], cwd=temp, check=True)
                with (temp/names[0]).open('w') as out:
                    subprocess.run([work/TOOLS[1], str(width), '2'], cwd=temp, stdout=out, check=True)
                subprocess.run([work/TOOLS[2], str(width)], cwd=temp, check=True)
                subprocess.run([work/TOOLS[3], str(width), '6', names[2]], cwd=temp, check=True)
                if width == 12:
                    for j in range(7):
                        (temp/f'w4_port_12_{j}.bin').rename(temp/f'w4_packet_radius_{j}.bin')
                for s in names:
                    assert digest(temp/s) == published[s], s
                for s in names:
                    os.replace(temp/s, work/s)
        print('Verified generated tables at width', width, flush=True)
    atomic_write(work/'ready', digest(HERE/'MANIFEST.sha256')+'\n')


def valid_board(board, cell):
    return (len(board) == N and sorted(board) == list(range(N))
            and board[:4] == [10,11,12,13] and (board[4],board[20]) == cell
            and sum(y < x for i,x in enumerate(board) for y in board[i+1:]) % 2 == 0)


def validate(record, cell, version):
    assert record['version'] == version and record['cell'] == list(cell)
    boards = record['open_boards']
    assert all(valid_board(p, cell) for p in boards)
    assert len({tuple(p) for p in boards}) == len(boards)
    raw, masks, visits, terminals, unresolved = record['counts']
    assert all(isinstance(i,int) and i >= 0 for i in record['counts'])
    assert masks <= raw and unresolved == len(boards) <= terminals <= visits
    return record


def receipt_path(out, cell):
    return out/('cell-%02d-%02d.json' % cell)


def run_cells(work, out, cells):
    version = digest(HERE/'MANIFEST.sha256')
    assert (work/'ready').read_text().strip() == version, 'Run prepare for this source bundle'
    out.mkdir(exist_ok=True, parents=True)
    jobs = []
    for c in cells:
        path = receipt_path(out,c)
        if path.exists():
            validate(json.loads(path.read_text()), c, version)
        else:
            jobs.append(c)
    if not jobs:
        return
    args = [work/'worker','38',work/'priority-projected38','4','1','1','--four-boundary-domains']
    env = dict(os.environ, WRAPPED4_TABLES=str(work))
    # The total input for all cells fits in a pipe. Commit each receipt immediately after its row.
    with subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                          cwd=work, env=env) as proc:
        try:
            for x,y in jobs:
                proc.stdin.write(f'10 4 {(x-4)%N} 20 {(y-20)%N}\n')
            proc.stdin.close()
            index = 0
            boards = []
            for line in proc.stdout:
                if line.startswith('OPEN '):
                    boards.append(list(map(int,line.split()[1:])))
                    continue
                match = ROW.fullmatch(line.strip())
                if not match or index == len(jobs):
                    raise ValueError('Unexpected worker row: '+line)
                i,j,*counts = map(int,match.groups())
                cell = ((4+i)%N, (20+j)%N)
                assert cell == jobs[index]
                record = validate(dict(version=version,cell=list(cell),counts=counts,
                                       open_boards=boards),cell,version)
                atomic_write(receipt_path(out,cell), json.dumps(record)+'\n')
                print('Finished',cell,'prefixes',counts[2],'unpriced',counts[-1],flush=True)
                index += 1
                boards = []
            if proc.wait() or index != len(jobs) or boards:
                raise RuntimeError('Incomplete worker output')
        except BaseException:
            proc.kill()
            raise


def merge(out, words):
    version = digest(HERE/'MANIFEST.sha256')
    missing = [cell for cell in CELLS if not receipt_path(out,cell).is_file()]
    records = [validate(json.loads(receipt_path(out,c).read_text()),c,version) for c in CELLS
               if c not in missing]
    unresolved = {tuple(p) for row in records for p in row['open_boards']}
    if words:
        for line in words.read_text().splitlines():
            row = json.loads(line)
            board = list(row['board'])
            key = tuple(board)
            assert key in unresolved and len(row['word']) <= 38
            for g in row['word']:
                assert type(g) is int and 1 <= abs(g) <= N
                sites = [(abs(g)-1+j)%N for j in range(4)]
                old = [board[i] for i in sites]
                for j,i in enumerate(sites):
                    board[i] = old[(j+(1 if g>0 else -1))%4]
            assert board == list(range(N))
            unresolved.remove(key)
    print('Cells',len(records),'of',len(CELLS),'prefixes',sum(r['counts'][2] for r in records),
          'physical terminals',sum(r['counts'][3] for r in records),'still unpriced',len(unresolved))
    if missing or unresolved:
        if missing:
            print('Missing cells:', missing)
        return 2
    print('All',factorial(17)//2,'even labeled completions at the fixed start meet 38.')
    return 0


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,default=HERE/'work')
    parser.add_argument('--out',type=Path,default=HERE/'receipts')
    sub = parser.add_subparsers(dest='mode',required=True)
    sub.add_parser('prepare').add_argument('--reuse',type=Path)
    run = sub.add_parser('run')
    run.add_argument('--shard',type=int,default=0)
    run.add_argument('--shards',type=int,default=1)
    run.add_argument('--cell',type=int,nargs=2,metavar=('P4','P20'))
    sub.add_parser('merge').add_argument('--words',type=Path)
    args = parser.parse_args()
    assert len(CELLS)==272 and len(CELLS)*factorial(15)//2 == factorial(17)//2
    if args.mode == 'prepare':
        prepare(args.work.resolve(),args.reuse.resolve() if args.reuse else None)
    elif args.mode == 'run':
        if not (0<=args.shard<args.shards) or (args.cell and tuple(args.cell) not in CELLS):
            parser.error('Invalid shard or cell')
        run_cells(args.work.resolve(),args.out.resolve(),
                  [tuple(args.cell)] if args.cell else CELLS[args.shard::args.shards])
    else:
        raise SystemExit(merge(args.out.resolve(),args.words))
