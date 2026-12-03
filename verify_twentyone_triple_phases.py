"""Verify the 21-site signed bounds for independently placed partitions into triples."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess

from verify_twentyone_travel_ranges import prepare_physical
from verify_triple_tiles import turn


def counts(m):
    n = 3*m
    per_pair = factorial(m)*6**m
    double = m*2**m
    total = 9*per_pair-18*double+2*n
    # The rotations and reflections are all even at 9 and 21 sites.
    assert n%4==1
    even = (9*per_pair-18*double)//2+2*n
    return per_pair,even,total-even


def literal():
    n = 9
    tiles = [{frozenset((a+3*i+j)%n for j in range(3)) for i in range(3)} for a in range(3)]
    index = {cell:b for b,T in enumerate(tiles) for cell in T}
    found = Counter()
    for p in permutations(range(n)):
        hits = 0
        for a in range(3):
            b = index.get(frozenset(p[(a+j)%n] for j in range(3)))
            if b is not None and all(frozenset(p[(a+3*i+j)%n] for j in range(3)) in tiles[b] for i in (1,2)):
                hits += 1
        if hits:
            sign = sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            found[hits,sign] += 1
    _,e,o = counts(3)
    assert sum(c for (h,p),c in found.items() if p==0)==e
    assert sum(c for (h,p),c in found.items() if p==1)==o
    assert (found[3,0],found[3,1])==(18,0)
    k,e,o = counts(7)
    assert (k,e,o)==(1410877440,6348940458,6348940416)
    assert (factorial(7)+6*7)//7==726
    print('Distinct 21-site boards, even and odd',e,o,'total',e+o,flush=True)
    assert 190*k==268066713600


def aligned_neighbors():
    grid=tuple(7<<(3*j) for j in range(7))
    masks={sum(1<<i for i in group) for group in combinations(range(21),3)}
    transitions=[]
    for step in range(1,22):
        for sign in (-1,1):
            p=list(range(21))
            turn(p,step*sign,True)
            transitions.append({m:sum(1<<p[j] for j in range(21) if m&(1<<j)) for m in masks})
    layer=seen={grid}
    for expected in ({5:35},{5:28,4:252,3:350}):
        layer={tuple(sorted(t[m] for m in part)) for part in layer for t in transitions}-seen
        assert Counter(len(set(part)&set(grid)) for part in layer)==expected
        seen=seen|layer
    assert len(seen)*factorial(7)*6**7//2==469822187520
    print('Aligned one- and two-turn quotient shells',35,630,'even boards within two',469822187520,flush=True)


SUMMARY = re.compile(r'Phase (\d+) separation (\d+) shard (\d+) representatives (\d+) boards (\d+) '
                     r'after pair edges (\d+) forward (\d+) both (\d+) tests (\d+) open (\d+)')
BASIC = {
    0: (2015136,1534952,1061644,1061644),
    1: (1594080,1486512,1313928,1313928),
    2: (1594080,1486512,1313928,1313928),
}
BROKEN = {
    (0,1):(140135712,123870766,91253292,91253292),
    (1,1):(113238348,107731736,88520201,88520201),
    (0,2):(174586352,159836134,122355704,122355704),
    (1,2):(163141964,155692489,121293931,121293931),
    (0,3):(188117008,174525258,137733656,137733656),
    (1,3):(186651322,178393820,145060857,145060350),
}

def broken_grid_counts(work):
    project=Path(__file__).resolve().parent
    program=work/'grid-unions'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                    project/'verify_twentyone_triple_grid_counts.cpp','-o',program],check=True)
    rows=subprocess.check_output([program,'--neighbors'],text=True).splitlines()
    assert rows==['Sign 0 one 134033356800 two 389312 three 3388 union 1206293223912',
                  'Sign 1 one 134033356800 two 389312 three 5635 union 1206293237394',
                  'Even one-turn neighborhoods partitions 17748 orbits 438 single 12520126402560 '
                  'double 669005568 triple 13105092 union 37558385296068']
    print(*rows,sep='\n',flush=True)


def replay(graphs,tables,phases,separations,work):
    project = Path(__file__).resolve().parent
    charts = prepare_physical(tables.resolve(),{37,38},False,work)
    native = work/'triple-phases'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                    project/'verify_twentyone_triple_phases.cpp',project/'verify_twentyone_rotation_charts.cpp',
                    '-o',native],check=True)
    for sep in separations:
        for phase in phases:
            command = [native,graphs.resolve(),str(phase),str(sep),'1','0']
            log = subprocess.check_output(command,env=charts,cwd=work,text=True)
            assert not any(row.startswith('Open ') for row in log.splitlines())
            result = SUMMARY.fullmatch(log.splitlines()[-1])
            assert result
            s,d,shard,reps,total,*stages,unresolved = map(int,result.groups())
            assert (s,d,shard,unresolved)==(phase,sep,0,0)
            assert (reps,total)==((45360,12697896960) if sep else (726,1410877440))
            if sep==0:
                assert tuple(stages)==BASIC[phase]
            else:
                assert tuple(stages)==BROKEN[min(phase,3-phase),sep]
            print(log.splitlines()[-1],flush=True)


def aligned_maximum(tables,work):
    project = Path(__file__).resolve().parent
    charts = prepare_physical(tables.resolve(),{36},False,work)
    native = work/'seven-bin-maximum'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                    project/'verify_seven_bin_maximum.cpp',project/'verify_twentyone_rotation_charts.cpp',
                    '-o',native],check=True)
    log = subprocess.check_output([native,'1','0'],env=charts,cwd=work,text=True)
    assert log.splitlines()[-1]==('Seven aligned representatives 726 charged analytically 55707264 '
                                   'retained 328 tested 45909504 four-bin certificates 232')
    print(log.splitlines()[-1],flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--replay',type=Path,metavar='PRIORITY_GRAPH_DIRECTORY')
    cli.add_argument('--tables',type=Path,metavar='TWELVE_SITE_TABLE_DIRECTORY')
    cli.add_argument('--phase',type=int,choices=(0,1,2))
    cli.add_argument('--separation',type=int,choices=(0,1,2,3))
    cli.add_argument('--broken-pairs',action='store_true',help='check all three separations between the two incomplete target bins')
    cli.add_argument('--count-broken',action='store_true',help='count distinct labeled boards over all phases')
    cli.add_argument('--aligned-maximum',action='store_true',help='prove the aligned even cap of 36')
    args = cli.parse_args()
    if (args.separation is not None or args.broken_pairs) and not args.replay:
        cli.error('Supply --replay for the two-bin check.')
    if args.broken_pairs and args.separation is not None:
        cli.error('Select a single separation or all broken pairs.')
    if args.aligned_maximum:
        if not args.tables:
            cli.error('The aligned maximum requires --tables.')
    elif bool(args.replay)!=bool(args.tables):
        cli.error('Supply both the graph and physical-table directories for the marked-window replay.')
    literal()
    aligned_neighbors()
    if args.replay or args.aligned_maximum or args.count_broken:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            if args.count_broken or args.broken_pairs:
                broken_grid_counts(work)
            if args.replay:
                separations = (1,2,3) if args.broken_pairs else (args.separation or 0,)
                phases = ((0,1) if any(separations) else (0,1,2)) if args.phase is None else (args.phase,)
                replay(args.replay,args.tables,phases,separations,work)
            if args.aligned_maximum:
                marked = work/'aligned'
                marked.mkdir()
                aligned_maximum(args.tables,marked)
