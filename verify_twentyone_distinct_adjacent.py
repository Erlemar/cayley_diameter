"""Verify all phases of cyclic words using each adjacent swap at most once."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import os
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_tight_rings import DATA,HERE,build,digest
from wrapped4_general import minimum_lift,outgoing_counts
from wrapped4_one_chord import shortest_word
from wrapped4_rotation_words import rotation_word
from wrapped4_single_site import turn


PHASES = ((299522804,715,1071,43),(299546564,693,1743,105))
CLASSES = ((524288,507954),(262144,254482),(262144,254988),(327680,319370),
           (425984,416000),(557056,545088),(729088,714848),(954368,937592),
           (32768,32768),(49939,47899))
SCREENS = {
    37: ((22146620,6780846,7336506,1154,4359416),(0,0,0,0,0),
         (583273,106491,85531,53,230531)),
    38: ((28706754,8456526,5168940,0,0),(476344,135540,76244,0,0),(0,0,0,0,0)),
}


def literal_counts(n):
    """All orders of each subset of generators on an odd control circle."""
    identity=tuple(range(n))
    by_mask=[{identity}]
    for mask in range(1,1<<n):
        boards=set()
        for i in range(n):
            if mask>>i&1:
                j=(i+1)%n
                for p in by_mask[mask^(1<<i)]:
                    q=list(p)
                    q[i],q[j]=q[j],q[i]
                    boards.add(tuple(q))
        by_mask.append(boards)
    relative=set.union(*by_mask)
    counts=Counter()
    for p in relative:
        sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
        bits=sum(1<<(t-1) for t in (1,2) if tuple((x+t)%n for x in p) in relative)
        counts[sign,bits]+=1
    return tuple(tuple(counts[s,b] for b in range(4)) for s in (0,1))


def incidence(exe):
    lines=subprocess.check_output([exe,'--count'],text=True).splitlines()
    assert len(lines)==2
    for sign,line in enumerate(lines):
        assert line.split()[:3]==['Phase','incidence',str(sign)]
    return tuple(tuple(map(int,line.split()[3:])) for line in lines)


def sharp_examples():
    steps=0
    for shift in (10,11):
        for site in range(-1,21):
            board=[(i+shift)%21 for i in range(21)]
            if site==-1:
                moves=rotation_word(21,shift)
                cap,length=38,110
            else:
                j=(site+1)%21
                board[site],board[j]=board[j],board[site]
                moves=shortest_word(21,shift,site,j)
                cap,length=37,109
            assert sum(outgoing_counts(minimum_lift(board)))==length
            assert len(moves)==cap
            for g in moves:
                turn(board,abs(g)-1,4,1 if g>0 else -1)
            assert board==list(range(21))
            steps+=len(moves)
    assert steps==1630
    print('Replayed 44 exact central examples in 1,630 physical turns.',flush=True)


def counts(work):
    for n in (5,7,9):
        exe=work/f'count{n}'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                        f'-DDISTINCT_ADJACENT_CENSUS_SIZE={n}',HERE/'verify_twentyone_distinct_adjacent.cpp',
                        '-o',exe],check=True)
        got=incidence(exe)
        assert got==literal_counts(n)
        print('All distinct-generator words at',n,'sites, phase incidence',got,flush=True)
    exe=build('verify_twentyone_distinct_adjacent',work)
    assert incidence(exe)==PHASES
    print('Labeled boards in the full 21-site phase union, even and odd',
          *(21*row[0] for row in PHASES),flush=True)
    return exe


def physical(work,exe,graphs,tables):
    for name,sha in DATA.items():
        assert digest(graphs/name)==sha,name
    packets=re.findall(r'^([0-9a-f]{64}) +(w4_packet_radius_[0-6]\.bin)$',
                       (HERE/'twenty_certificate.txt').read_text(),re.M)
    assert len(packets)==7
    for checksum,name in packets:
        assert digest(tables/name)==checksum,name
    boards=work/'boards'
    lines=subprocess.check_output([exe,boards],text=True).splitlines()
    assert lines[0]=='Free-cut sets 2094456 2688 7' and len(lines)==11
    for i,line in enumerate(lines[1:]):
        assert line.split()[:2]==['Class',str(i)]
        assert tuple(map(int,line.split()[2:]))==CLASSES[i]
    screen=build('verify_twentyone_tight_destinations',work)
    pricer=build('verify_twentyone_walk_terminals',work)
    for cap in (38,37):
        terms=work/f'terminals{cap}'
        lines=subprocess.check_output([screen,str(cap),graphs,boards,terms,'--all-populations'],text=True).splitlines()
        assert len(lines)==20
        for i,line in enumerate(lines):
            budget,group,*cols=map(int,line.split())
            assert (budget,group)==(cap,i+1)
            assert tuple(cols)==(SCREENS[cap][i] if i<3 else (0,)*5)
        expected=sum(row[-1] for row in SCREENS[cap])
        if expected:
            log=work/f'prices{cap}'
            with log.open('w') as out, terms.open() as inp, subprocess.Popen(
                    [pricer,HERE/'shortened_grid_profiles.txt',tables,str(cap)],
                    stdin=subprocess.PIPE, stdout=out, text=True) as run:
                sent=0
                for line in inp:
                    tag,phase,board=line.split(' ',2)
                    assert int(tag)>0 and 0<=int(phase)<21
                    run.stdin.write(tag+' '+board)
                    sent+=1
                run.stdin.close()
                assert run.wait()==0 and sent==expected
            receipt=Counter()
            for line in log.read_text().splitlines():
                assert not line.startswith('Open ')
                if line.startswith('Root '):
                    _,tag,*methods=line.split()
                    nums=list(map(int,methods))
                    assert len(nums)==6 and nums[-1]==0 and tag not in receipt
                    assert nums[1]==sum(nums)
                    receipt[tag]=sum(nums)
            assert dict(receipt)=={tag:row[-1] for tag,row in zip(('1','22','333'),SCREENS[cap]) if row[-1]}
        else:
            assert terms.stat().st_size==0
        print('Signed budget',cap,'physical terminals',expected,'open',0,flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    args=parser.parse_args()
    if bool(args.graphs)!=bool(args.tables):
        parser.error('Supply the graph and table directories together.')
    sharp_examples()
    with TemporaryDirectory() as path:
        work=Path(path)
        exe=counts(work)
        if args.graphs:
            physical(work,exe,args.graphs.resolve(),args.tables.resolve())


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
