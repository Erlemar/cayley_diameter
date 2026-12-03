"""Count each signed run class independently and optionally replay its physical bound."""

import argparse
from collections import Counter
from itertools import permutations
from math import comb, factorial, gcd
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_travel_ranges import PROJECT, prepare_physical
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_single_site import turn


# Disjoint cycles of the permutation before the central label rotation.
WITNESSES = {
    3: (((0,1,2),), ((0,1),)),
    4: (((0,3),(1,4)), ((0,2),)),
    5: (((0,1),(2,3)), ((0,1,3,2),)),
    6: (((0,1),(2,4)), ((0,1,4,2),)),
    7: (((0,1),(3,5)), ((0,1),(2,3),(4,5))),
    8: (((0,2),(4,6)), ((0,1),(2,3),(4,6))),
    9: (((0,1),(2,3),(4,5),(6,7)), ((0,1),(2,3),(5,7))),
}

# The only two budget-36 terminal exceptions to the nine-run physical chart.
LAYER_WORDS = {
    (13,11,12,15,14,16,17,18,19,20,0,3,2,1,4,5,6,7,8,9,10):
        (-13,5,3,-18,11,-19,16,-13,8,-21,6,-14,11,3,2,1,15,-14,-18,-19,-20,17,-21,-4,-1,-5,-2,16,-7,20,-4,10,9,-6,-7,19),
    (11,12,10,14,13,15,16,17,18,19,20,2,1,0,3,4,5,6,7,8,9):
        (-18,5,-19,3,-20,17,16,-21,-1,-13,15,-2,-4,14,20,11,-17,10,-18,-19,-1,8,7,-4,-5,-9,-6,3,-12,2,20,-13,16,15,-18,-19),
}


def check_witnesses():
    for p,word in LAYER_WORDS.items():
        assert sum(outgoing_counts(minimum_lift(p))) == 106 and len(word) == 36
        board = list(p)
        for v in word:
            turn(board,abs(v)-1,4,1 if v > 0 else -1)
        assert board == list(range(21))
    for n in (15,21,27,33):
        b = n//2
        area = b*(n-b)
        target = (area+4)//3
        for runs,pair in WITNESSES.items():
            for sign,cycles in enumerate(pair):
                order = list(range(n))
                for cycle in cycles:
                    for i,site in enumerate(cycle):
                        order[site] = cycle[(i+1)%len(cycle)]
                inversions = sum(x > y for i,x in enumerate(order) for y in order[i+1:])
                defect = sum(abs(x-i) for i,x in enumerate(order)) - inversions
                board = [(x+b)%n for x in order]
                assert sum(board[(i+1)%n] != (x+1)%n for i,x in enumerate(board)) == runs
                assert inversions%2 == sign and defect in ((2,4),(1,3))[sign]
                score = area-defect
                assert sum(outgoing_counts(minimum_lift(board))) == score
                assert score//3+score%3 == target-2+sign


def run_orders(k):
    return sum((-1)**j * comb(k,j) * factorial(k-j-1) for j in range(k)) + (-1)**k


def signed_counts(n, k):
    """Root a run at one source and one target site. Odd-width blocks carry the sign."""
    assert n%2 == 1 and 3 <= k <= n
    weights = []
    for mask in range(1 << k):
        minimum = 2*k - mask.bit_count()
        spare = n - minimum
        weights.append(comb(spare//2+k-1,k-1) if spare >= 0 and spare%2 == 0 else 0)
    rooted = [0,0]
    orders = 0
    for rest in permutations(range(1,k)):
        order = (0,*rest)
        if any(order[(i+1)%k] == (order[i]+1)%k for i in range(k)):
            continue
        orders += 1
        inversions = [0]*k
        for i, block in enumerate(order):
            inversions[block] = sum(1 << j for j in order[i+1:] if j < block)
        signs = bytearray(1 << k)
        for mask in range(1,1 << k):
            top = mask.bit_length()-1
            rest_mask = mask ^ (1 << top)
            signs[mask] = signs[rest_mask] ^ ((rest_mask & inversions[top]).bit_count() & 1)
            rooted[signs[mask]] += weights[mask]
        rooted[0] += weights[0]
    assert orders == run_orders(k)
    even, odd = (count*n*n for count in rooted)
    assert even%k == odd%k == 0
    assert (even+odd)//k == n*comb(n,k)*orders
    return even//k, odd//k


def calibration():
    n = 7
    direct = Counter()
    for p in permutations(range(n)):
        k = sum(p[(i+1)%n] != (x+1)%n for i,x in enumerate(p))
        sign = sum(x > y for i,x in enumerate(p) for y in p[i+1:])%2
        direct[k,sign] += 1
    assert direct[0,0] == n
    for k in range(3,n+1):
        assert signed_counts(n,k) == (direct[k,0],direct[k,1])


def check_replay(program, work, environment, k, cap, counts):
    n = 21
    subsets = 0
    for shift in range(n):
        cycles = gcd(shift,n)
        length = n//cycles
        if k%length == 0:
            subsets += comb(cycles,k//length)
    assert subsets%n == 0
    command = [str(program),str(work/'graph37'),str(work/f'graph{cap}'),str(k),str(int(cap == 36))]
    finished = subprocess.run(command,cwd=work,env=environment,text=True,stdout=subprocess.PIPE)
    output = finished.stdout
    if finished.returncode:
        print(output,flush=True)
        finished.check_returncode()
    line = output.splitlines()[-1]
    fields = re.fullmatch(r'Runs (\d+) even budget (\d+) subsets (\d+) orders (\d+) templates (\d+) '
                          r'labeled even (\d+) odd (\d+) common (\d+) travel (\d+) windows (\d+) '
                          r'charts (\d+) high (\d+) unresolved (\d+)',line)
    assert fields and '\nOpen ' not in '\n'+output
    runs,budget,orbits,orders,templates,even,odd,common,tails,windows,charts,high,open_count = map(int,fields.groups())
    assert (runs,budget,orbits,orders) == (k,cap,subsets//n,run_orders(k))
    assert templates == orbits*orders and (even,odd) == counts and open_count == 0
    layer_boards = [tuple(map(int,row.split()[1:])) for row in output.splitlines() if row.startswith('Layer106 ')]
    assert len(layer_boards) == high
    assert set(layer_boards) == (set(LAYER_WORDS) if (k,cap) == (9,36) else set())
    checks = common+tails+windows+charts
    if cap == 38:
        assert checks == n*templates and high == 0
    else:
        assert 0 < checks <= n*templates and tails == 0 and high <= charts
    print(line,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='TABLE_DIRECTORY')
    parser.add_argument('--runs',type=int,choices=range(3,10),nargs='+')
    parser.add_argument('--even-36',action='store_true',help='check even nonrotations at budget 36')
    args = parser.parse_args()
    chosen = sorted(set(args.runs or range(3,10)))
    calibration()
    check_witnesses()
    counts = {}
    for k in chosen:
        counts[k] = signed_counts(21,k)
        print('Runs',k,'labeled even and odd',*counts[k],flush=True)
    if chosen == list(range(3,10)):
        assert 21+sum(sum(row) for row in counts.values()) == 89074658862
    if args.replay:
        cap = 36 if args.even_36 else 38
        with TemporaryDirectory() as directory:
            work = Path(directory)
            env = prepare_physical(args.replay,{37,cap},False,work)
            program = work/'census'
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-pthread','-I'+str(PROJECT),
                            str(PROJECT/'verify_twentyone_run_census.cpp'),
                            str(work/'signed-hall-terminal.cpp'),'-o',str(program)],check=True)
            for k in chosen:
                check_replay(program,work,env,k,cap,counts[k])
