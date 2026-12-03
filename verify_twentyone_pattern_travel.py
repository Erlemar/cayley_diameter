"""Count short-run certificates inside the unresolved signed travel bands."""

import argparse
from collections import Counter
from itertools import permutations, product
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_adjacent_layers import build
from wrapped4_single_site import turn


def signed_patterns(n, radius):
    straight = {tuple((i+offset)%n for i in range(3)) for offset in range(-radius,radius+1)}
    even = straight.copy()
    for start, direction in product(range(n), (-1,1)):
        move = list(range(n))
        turn(move,start,4,direction)
        even.update(tuple(move[site] for site in pattern) for pattern in straight)
    return even,straight


def parity(board):
    return sum(x>y for i,x in enumerate(board) for y in board[i+1:])%2


def queries(n, shift, patterns, bands):
    starts = (0,shift) if shift else (0,)
    fixed = sorted({(start+j)%n for start in starts for j in range(3)})
    ranks = [r for r in range(n) if r not in fixed]
    result = Counter()
    for sign, group in enumerate(patterns):
        for pair in product(group,repeat=len(starts)):
            placements = {}
            valid = True
            for start, pattern in zip(starts,pair):
                for j,site in enumerate(pattern):
                    rank, actual = (j+start)%n, (site+start)%n
                    if rank in placements and placements[rank]!=actual:
                        valid = False
                    placements[rank]=actual
            if not valid or len(set(placements.values()))!=len(fixed):
                continue
            free = sorted(set(range(n))-set(placements.values()))
            mask = sum(1<<v for v in free)
            cost = sum(min(abs(r-v),n-abs(r-v)) for r,v in placements.items())
            base = placements | dict(zip(ranks,free))
            correction = parity([base[r] for r in range(n)])
            lo,hi = bands[sign]
            result[sign,mask,correction^sign,lo-cost,hi-cost] += 1
    return ranks,result


def count(program, n, shift, patterns, bands):
    ranks,parts = queries(n,shift,patterns,bands)
    rows = [f'{n} {len(ranks)}', ' '.join(map(str,ranks))]
    rows.extend(' '.join(map(str,(*key,freq))) for key,freq in parts.items())
    out = subprocess.check_output([str(program)],input='\n'.join(rows)+'\n',text=True)
    return tuple(map(int,out.split()))


def controls(program):
    for n,radius in ((7,1),(8,2)):
        pats = signed_patterns(n,radius)
        bands = ((8,13),(9,15))
        direct = [[0,0] for _ in range(n//2+1)]
        for p in permutations(range(n)):
            s = parity(p)
            travel = sum(min(abs(i-v),n-abs(i-v)) for i,v in enumerate(p))
            if not bands[s][0]<=travel<=bands[s][1] or p[:3] not in pats[s]:
                continue
            for j in range(n//2+1):
                if tuple((p[(j+k)%n]-j)%n for k in range(3)) in pats[s]:
                    direct[j][s] += 1
        for j,row in enumerate(direct):
            assert count(program,n,j,pats,bands) == tuple(row)
    print('Independent signed travel controls on all 45,360 boards of sizes seven and eight',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part',type=int,choices=range(11),metavar='SHIFT')
    args = parser.parse_args()
    patterns = signed_patterns(21,5)
    assert tuple(map(len,patterns)) == (103,11)
    bands = ((135,179),(124,183))
    with TemporaryDirectory() as tmp:
        program = Path(tmp)/'pattern-travel'
        build(Path(__file__).with_suffix('.cpp'),program)
        controls(program)
        results = {}
        for shift in ([args.part] if args.part is not None else range(11)):
            results[shift] = count(program,21,shift,patterns,bands)
            print('Rank separation',shift,'middle travel, even and odd',*results[shift],flush=True)
        if args.part is None:
            additional = [21*(results[0][s]-sum(results[d][s] for d in range(1,11))) for s in (0,1)]
            assert results[0] == (3318003994216210,1958972781559716)
            assert additional == [63341987822943102,39500755889357826]
            tails = 45578688129672932907
            grand = tails+sum(additional)
            assert grand==45681530873385233835
            print('Additional distinct boards, lower bounds by sign',*additional,flush=True)
            print('Certified union, lower bound',grand,'of',factorial(21),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
