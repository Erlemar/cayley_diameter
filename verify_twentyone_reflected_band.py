"""Verify the signed 21-site bounds under a uniform distance from one reflection."""
from argparse import ArgumentParser
from itertools import permutations
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_reflected_band import distance
from verify_tight_ring_small_deficits import physical
from verify_twentyone_relative_travel import authenticate
from verify_twentyone_tight_rings import HERE, build, digest
from wrapped4_general import minimum_lift, outgoing_counts

# Counts of viable masks, four named ranks, roots after travel, visits, completed tests and terminals.
SEARCH={(37,4):(9,16,16,175,0,0),(38,4):(0,0,0,0,0,0),
        (38,5):(2384,34678,34678,590771,0,0),
        (37,5):(19282,663134,663134,64511352,2463151,274143),
        (38,6):(65864,15176008,15175264,8952881872,329405933,21875532)}
HASH={(37,5):'e93d849db4ea20ef084999da7e164abb7c480b1152f6fef3b3394ee62e1d894c',
      (38,6):'4a1ed0bedfbb78964e8cdc4e39b120f260f99d2f6bfd41840e4ee891e48b6776'}
METHODS={(37,5):(141236,132906,1,0,0,0), (38,6):(3884602, 17990930, 0, 0, 0, 0)}
REPORT=re.compile(r'Band (\d+) (\d+) (\d+) masks (\d+) marked (\d+) roots (\d+) visits (\d+) complete (\d+) terminals (\d+)')


def examples():
    cases=[
        ((14,13,12,11,4,9,19,18,17,1,15,3,2,20,0,10,16,8,7,6,5),
         (-4,3,15,9,-5,14,12,19,-20,-17,-2,20,10,8,-5,-18,-6,-7,-19,3,2,-13,10,-14,-20,-15,8,-4,-9,2,-5),
         (5,91,71,49,148,93,31)),
        ((4,12,13,10,11,19,18,1,17,16,5,14,3,2,0,20,8,7,6,9,15),
         (-15,20,5,-19,-10,-21,16,4,9,3,2,14,-6,-8,-11,20,2,-13,19,17,-14,-15,-20,12,21,18,-15,-15,-5,-4,-8,-9),
         (6,105,63,60,157,92,32)),
    ]
    for p,word,want in cases:
        bands=[[distance(i+x-b,21) for i,x in enumerate(p)] for b in range(21)]
        rotations=[[distance(x-i-b,21) for i,x in enumerate(p)] for b in range(21)]
        adjacent=lambda v:sum(outgoing_counts(minimum_lift(v)))
        rho=min(adjacent([(b-x)%21 for x in p]) for b in range(21))
        d=adjacent(p)
        lower=(d+2)//3
        assert (min(map(max,bands)),min(map(sum,bands)),min(map(sum,rotations)),
                rho,sum(rotations[0]),d,len(word))==want
        assert len(word)==lower+(d-lower)%2
        physical(list(p),word)
        print('Minimum reflecting band, reflected travel and exact four-turn distance',want[0],want[1],len(word),flush=True)


def small_control():
    # Take actual prefix and mark conditions on seven sites, then compare two independent orderings.
    n=7
    for width in (1,2):
        full=(1<<n)-1
        def pass_window(p,o):
            images=[p[(j+o)%n] for j in range(3)]
            mask=sum(1<<((j-o)%n) for j in images)
            a,b,c,z=[(p[(o+j)%n]-o)%n for j in (0,2,3,-1)]
            return (mask+2*a+3*b+c+z)%11!=0
        def fits(p):
            return all(distance(i+x-2,n)<=width for i,x in enumerate(p))
        expect={p for p in permutations(range(n)) if fits(p) and all(pass_window(p,o) for o in range(n))}
        got=set()
        for mask in range(1<<n):
            if mask.bit_count()!=3:continue
            rs=tuple(x for x in range(n) if mask>>x&1)
            bs=tuple(x for x in range(n) if (full^mask)>>x&1)
            for a,b in permutations(rs,2):
                for c,z in permutations(bs,2):
                    p=[a,-1,b,c,-1,-1,z]
                    p[1]=next(iter(set(rs)-{a,b}))
                    if not pass_window(p,0):continue
                    for p[4],p[5] in permutations(set(bs)-{c,z}):
                        if fits(p) and all(pass_window(p,o) for o in range(1,n)):got.add(tuple(p))
        assert got==expect and got
    print('Direct seven-site band and marked-window control verified.',flush=True)


def replay(graphs,tables,selected):
    authenticate(graphs,tables)
    with TemporaryDirectory() as temporary:
        tmp=Path(temporary)
        screen=build('verify_twentyone_reflected_band',tmp)
        price=build('verify_twentyone_walk_terminals',tmp)
        for cap,width in selected:
            output=tmp/'terminals'
            result=subprocess.check_output([screen,graphs,str(cap),str(width),'9',output],text=True)
            match=REPORT.fullmatch(result.strip())
            assert match is not None
            c,w,b,*counts=map(int,match.groups())
            assert (c,w,b)==(cap,width,9) and tuple(counts)==SEARCH[cap,width]
            print(result.strip(),flush=True)
            if not counts[-1]:
                assert not output.stat().st_size
                continue
            assert digest(output)==HASH[cap,width] and output.stat().st_size==53*counts[-1]
            with (tmp/'price.log').open('w') as log, output.open('rb') as inp:
                run=subprocess.Popen([price,HERE/'shortened_grid_profiles.txt',tables,str(cap)],stdin=subprocess.PIPE,stdout=log)
                for row in inp:run.stdin.write(b'1 '+row)
                run.stdin.close()
                assert run.wait()==0
            lines=(tmp/'price.log').read_text().splitlines()
            roots=[tuple(map(int,line.split()[2:])) for line in lines if line.startswith('Root 1 ')]
            assert roots==[METHODS[cap,width]] and sum(roots[0])==counts[-1] and roots[0][-1]==0
            assert not any(line.startswith('Open ') for line in lines)
            print('All terminal prices',cap,width,*roots[0],flush=True)


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--graphs',type=Path)
    ap.add_argument('--tables',type=Path)
    ap.add_argument('--case',nargs=2,type=int,metavar=('CAP','WIDTH'))
    args=ap.parse_args()
    if not __debug__ or bool(args.graphs)!=bool(args.tables):ap.error('Enable assertions and supply both directories together.')
    cases=[tuple(args.case)] if args.case else list(SEARCH)
    if any(k not in SEARCH for k in cases):ap.error('Choose a certified sign and width.')
    examples()
    small_control()
    if args.graphs:replay(args.graphs.resolve(),args.tables.resolve(),cases)
