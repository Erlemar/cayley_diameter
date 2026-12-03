"""Verify the signed 21-site bounds on sparse diagonals of either slope."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

from verify_triple_tiles import turn
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS

PROJECT = Path(__file__).resolve().parent


def determinant(matrix):
    a = [row.copy() for row in matrix]
    n, sign, denominator = len(a), 1, 1
    for i in range(n-1):
        if not a[i][i]:
            pivot = next((j for j in range(i+1,n) if a[j][i]),None)
            if pivot is None:
                return 0
            a[i],a[pivot] = a[pivot],a[i]
            sign = -sign
        for j in range(i+1,n):
            for k in range(i+1,n):
                v = a[i][i]*a[j][k]-a[j][i]*a[i][k]
                a[j][k], r = divmod(v,denominator)
                assert r==0
        denominator = a[i][i]
    return sign*a[-1][-1]


def exact_support_counts(n, maximum=3):
    assert n%2 == 1
    full = (1<<n)-1
    counts, totals = {}, {}
    units = [u for u in range(1,n) if gcd(u,n)==1]
    def rotate(s,t):
        return ((s<<t)&full)|(s>>(n-t))
    for width in range(1,maximum+1):
        even = odd = 0
        for support in combinations(range(n),width):
            m = sum(1<<j for j in support)
            if m in counts:
                continue
            # Unit multiplication conjugates the board. Every destination rotation
            # on an odd circle also preserves sign. Only counting uses this orbit.
            scales = {sum(1<<((u*j)%n) for j in support) for u in units}
            orbit = {rotate(s,j) for s in scales for j in range(n)}
            rows = [rotate(m,i) for i in range(n)]
            @lru_cache(None)
            def permanent(used):
                if used==full:
                    return 1
                sites = rows[used.bit_count()]&~used
                total = 0
                while sites:
                    bit = sites&-sites
                    sites ^= bit
                    total += permanent(used|bit)
                return total
            per = permanent(0)
            permanent.cache_clear()
            det = determinant([[(row>>i)&1 for i in range(n)] for row in rows])
            assert (per+det)%2==0
            a,b = (per+det)//2,(per-det)//2
            subset = (m-1)&m
            while subset:
                se,so = counts[subset]
                a,b = a-se,b-so
                subset = (subset-1)&m
            assert min(a,b)>=0
            for s in orbit:
                counts[s] = a,b
            even += len(orbit)*a
            odd += len(orbit)*b
        totals[width] = even,odd
    return totals, counts


def signed_counts(n):
    return exact_support_counts(n)[0]


def literal():
    n = 9
    right = set()
    counts = Counter()
    for p in permutations(range(n)):
        width = len({(x-i)%n for i,x in enumerate(p)})
        if width>3:
            continue
        sign = sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
        counts[width,sign] += 1
        if not sign:
            right.add(p)
        else:
            for i in range(1,n+1):
                for direction in (-1,1):
                    q = list(p)
                    turn(q,i*direction,True)
                    right.add(tuple(q))
    left = {tuple(q.index(i) for i in range(n)) for q in right}
    assert {w:(counts[w,0],counts[w,1]) for w in (1,2,3)}==signed_counts(n)
    assert (len(right),len(right&left),len(right|left))==(26730,15066,38394)


def neighborhoods(work):
    exe = work/'neighbors'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                    PROJECT/'verify_sparse_diagonal_neighbors.cpp','-o',exe],check=True)
    for n, expected in ((9,(478,26730,15066,38394)),(21,(747769,178723629,27749925,329697333))):
        line = subprocess.check_output([exe,str(n),'3'],text=True).strip()
        fields = line.split()
        assert fields[:5]==['Diagonal','neighbors',str(n),'width','3']
        assert tuple(map(int,fields[6::2]))==expected
        print(line,flush=True)


def physical(work,graphs,tables):
    exe, env = build_physical_search(tables,work,'verify_twentyone_sparse_diagonals.cpp')
    result = subprocess.check_output([exe,graphs.resolve(),'3','0','1'],cwd=work,env=env,text=True)
    rows = result.splitlines()
    assert not any(row.startswith('Missing ') for row in rows)
    assert sum(row.startswith('Shape ') for row in rows)==64
    assert rows[-1]==('Sparse 3 0 1 shapes 64 raw 672795 canonical 32341 boards 6046593 4168332 '
                      'charts 2350 6928 482 4178 open 0 0 0 0')
    print(rows[-1],flush=True)


def four_diagonals(graphs, tables, workers):
    direct = Counter()
    for p in permutations(range(7)):
        mask = 0
        for i,x in enumerate(p):
            mask |= 1<<((x-i)%7)
        if mask.bit_count()<=4:
            direct[mask,sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2] += 1
    _, small = exact_support_counts(7,4)
    assert small == {s:(direct[s,0],direct[s,1]) for s in small}
    totals, counts = exact_support_counts(21,4)
    assert totals[4] == (1276815834,1164241764)
    assert 2*sum(sum(v) for v in totals.values()) == 4902551136
    for cap in (37,38):
        if graphs is not None:
            g = graphs/f'priority-projected{cap}'
            assert (file_hash(g),file_hash(Path(str(g)+'.bin'))) == GRAPH_DIGESTS[cap]
            edges = {37:'30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5',
                     38:'4deccf2e52442648951e813740170fef9246b84c8a8b79b9d384a433a73e037a'}
            assert file_hash(graphs/f'priority-edges{cap}') == edges[cap]
    shapes = {}
    covered = set()
    n, full = 21, (1<<21)-1
    def rotations(s):
        return {((s<<t)&full)|(s>>(n-t)) for t in range(n)}
    for mask in sorted(s for s in counts if s.bit_count()==4):
        if mask in covered:
            continue
        reflected = sum(1<<(-i%n) for i in range(n) if mask&(1<<i))
        phases = rotations(mask)
        orbit = phases | rotations(reflected)
        assert mask==min(orbit) and covered.isdisjoint(orbit)
        covered.update(orbit)
        shapes[mask] = len(phases)
    assert len(shapes)==165 and len(covered)==5985
    print("Signed four-residue populations per slope",totals[4],"physical supports",len(shapes),flush=True)
    if graphs is None:
        return
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe, env = build_physical_search(tables,work,'verify_twentyone_sparse_diagonals.cpp')
        order = sorted(shapes)
        def test(group):
            data = ''.join(f'{s}\n' for s in group)
            output = subprocess.check_output([exe,graphs.resolve(),'--supports'],input=data,text=True,cwd=work,env=env)
            assert 'Missing ' not in output
            rows = [l.split() for l in output.splitlines() if l.startswith('Support ')]
            assert [int(r[1]) for r in rows]==group
            for r,mask in zip(rows,group):
                assert r[2:11:2]==['raw','canonical','even','odd','charts'] and r[15:] == ['open']+['0']*4
                assert int(r[3])==sum(counts[mask])
                assert tuple(map(int,r[7:10:2]))==tuple(v*shapes[mask] for v in counts[mask])
            return [tuple(map(int,r[3:10:2]+r[11:15])) for r in rows]
        with ThreadPoolExecutor(workers) as pool:
            groups = pool.map(test,[order[j::workers] for j in range(min(len(order),workers))])
            total = tuple(map(sum,zip(*(r for group in groups for r in group))))
        assert total==(74124687,3531025,805047705,751570722,547933,2964207,5362,160330)
        print("Full four-diagonal physical replay",total,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables',type=Path,metavar='PHYSICAL_TABLE_DIRECTORY')
    parser.add_argument('--four',action='store_true',help='verify all supports of size four on either slope')
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    if args.workers<1:
        parser.error('Choose a positive worker count.')
    if bool(args.replay)!=bool(args.tables):
        parser.error('Supply the priority graph and physical-table directories together.')
    if args.four:
        four_diagonals(args.replay,args.tables,args.workers)
        raise SystemExit(0)
    literal()
    counts = signed_counts(21)
    assert counts=={1:(21,0),2:(3024,0),3:(6046593,4168332)}
    print('Exact signed populations by difference support',counts,flush=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        neighborhoods(work)
        if args.replay:
            physical(work,args.replay,args.tables)
