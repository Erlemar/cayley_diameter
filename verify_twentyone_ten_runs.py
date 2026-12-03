"""Count the ten-, eleven- and twelve-run families certified on 21 sites."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_adjacent_layers import PROJECT
from verify_twentyone_run_census import run_orders, signed_counts
from verify_twentyone_travel_ranges import prepare_physical
from verify_six_long_runs import layout
from wrapped4_general import minimum_lift, outgoing_counts

# Source bracelets, tested target orders summed over source bracelets, retained pairs,
# neighbor and common-interval reductions, then phase counts from each physical test.
TOTALS = (8524, 1025334912, 511873728, 447493623, 13021257, 867550184, 185645619, 25340005, 0)
ELEVEN_WIDTHS = (2, 6, 7)
ELEVEN_TOTALS = (1367, 1660457991, 834660132, 533408268, 70742276, 3296788960,
                 1126378257, 417534131, 0)
REMAINING_TOTALS = {
    3: (1141,1385941893,688154982,245006827,34333627,7477328026,520623065,505111815,82042182,0),
    4: (3500,4251355500,2124863420,631493029,94607514,27120789051,590145592,1271040202,392045572,0),
    5: (2370,2878775010,1437538983,480175118,69898328,17318013633,187627189,725349684,405785771,0),
}
TWELVE_PAIRS = (12, 161638764, 81531064, 2772933, 8076441, 0, 1264135669,
                203240720, 16939101, 0)
TWELVE_PROFILES = {
    (3,2): (170,2289882490,1131236468,493422117,63265045,6320042366,
            3826393374,1708656429,210443257,0),
    (4,2): (236,3178895692,1583074256,724386812,96862110,10046474584,
            3039859838,2450598234,461399358,0),
    (5,2): (236,3178895692,1576992333,757522785,108873660,10730861776,
            1262029762,2191328240,738293870,0),
    (6,2): (170,2289882490,1138832174,8228429,106316147,19688956490,
            165006835,949645368,706430865,0),
}
REPORT = (r'Subset representatives (\d+) orders (\d+) pairs (\d+) retained (\d+) neighbor (\d+) '
          r'common (\d+) travel (\d+) windows (\d+) physical (\d+) open (\d+)')


def verify_counts():
    orders = run_orders(10)
    even, odd = signed_counts(21, 10)
    assert (orders, even, odd) == (120288, 445468420152, 445509126216)
    assert even + odd == 21*orders*comb(21,10)
    # Only the identity rotation fixes a ten-subset. A reflection fixes one site and ten pairs.
    bracelets = (comb(21,10)//21 + comb(10,5))//2
    assert (bracelets, bracelets*orders) == TOTALS[:2]
    assert 21*(TOTALS[2]-TOTALS[3]-TOTALS[4]) == sum(TOTALS[5:8])
    print('Exactly ten runs, even', even, 'odd', odd, 'total', even+odd, flush=True)


@lru_cache(maxsize=None)
def path_partitions(k):
    """Keep the chosen circular joins. Each unchosen join starts another path."""
    partitions = []
    for g in range(1, k+1):
        coefficient = (-1)**(k-g)*factorial(g-1)
        for starts in combinations(range(k), g):
            paths = []
            for i, start in enumerate(starts):
                length = (starts[(i+1) % g]-start) % k or k
                paths.append(sum(1 << ((start+j) % k) for j in range(length)))
            partitions.append((coefficient, paths))
    return partitions


@lru_cache(maxsize=None)
def order_difference(k, odd_widths):
    """Signed inclusion-exclusion on the joins forbidden between successive runs."""
    full = (1 << k)-1
    canonical = min(((odd_widths << j) | (odd_widths >> (k-j))) & full for j in range(k))
    if canonical != odd_widths:
        return order_difference(k, canonical)
    # The prefix parity at each cut changes across exactly the odd paths.
    # At the circular seam the parity flips once more because n is odd.
    # Exactly one odd path means at most one change along the linear subsequence of cuts.
    single = [[0]*(k+1) for _ in range(2)]
    switched = [[0]*(k+1) for _ in range(2)]
    prefix = 0
    for i in range(k):
        for g in range(i+1, 1, -1):
            switched[prefix][g] += switched[prefix][g-1] + single[1-prefix][g-1]
            single[prefix][g] += single[prefix][g-1]
        single[prefix][1] += 1
        prefix ^= (odd_widths >> i) & 1
    assert prefix == 1
    difference = (-1)**k  # With every join imposed only the natural order remains.
    for g in range(1, k+1):
        ways = sum(single[b][g]+switched[b][g] for b in range(2))
        difference += ways*(-1)**(k-g)*factorial(g-1)
    return difference


def counts_by_longest(n, k):
    assert n % 2 == 1
    weights = Counter()
    for cuts in combinations(range(1, n), k-1):
        edges = (0, *cuts, n)
        widths = [b-a for a, b in zip(edges, edges[1:])]
        odd = sum((w % 2) << i for i, w in enumerate(widths))
        weights[max(widths), odd] += 1
    orders = run_orders(k)
    counts = Counter()
    for (length, odd), weight in weights.items():
        difference = order_difference(k, odd)
        even, remainder = divmod(orders+difference, 2)
        assert not remainder and 0 <= even <= orders
        counts[length, 0] += weight*even
        counts[length, 1] += weight*(orders-even)
    for key, value in counts.items():
        count, remainder = divmod(value*n*n, k)
        assert not remainder
        counts[key] = count
    return counts


def verify_eleven_counts():
    # Check the signed path argument against literal labeled boards.
    controls = Counter()
    for p in permutations(range(7)):
        cuts = [i for i in range(7) if p[i] != (p[i-1]+1) % 7]
        if len(cuts) == 5:
            longest = max((b-a) % 7 for a, b in zip(cuts, cuts[1:]+cuts[:1]))
            sign = sum(x > y for i, x in enumerate(p) for y in p[i+1:]) % 2
            controls[longest, sign] += 1
    assert controls == counts_by_longest(7, 5)
    for k in (5, 7, 9, 11):
        for odd in range(1, 1 << k, 17):
            if odd.bit_count() % 2:
                direct = (-1)**k + sum(coef for coef, paths in path_partitions(k)
                    if sum((odd & path).bit_count() % 2 for path in paths) == 1)
                assert direct == order_difference(k, odd)
    counts = counts_by_longest(21, 11)
    orders = run_orders(11)
    assert orders == 1214673
    # Count distinct source boundary sets a second way, without signs.
    def bounded(limit):
        return sum((-1)**j*comb(11, j)*comb(20-j*limit, 10) for j in range(10//limit+1))
    source_sets = {}
    reflected = Counter()
    for fixed_pairs in combinations(range(1, 11), 5):
        edges = sorted((0, *fixed_pairs, *(21-j for j in fixed_pairs)))
        reflected[max((b-a) % 21 for a, b in zip(edges, edges[1:]+edges[:1]))] += 1
    bracelets = {}
    for length in range(2, 12):
        num, rem = divmod(21*(bounded(length)-bounded(length-1)), 11)
        assert not rem and num % 21 == 0
        source_sets[length] = num
        bracelets[length], rem = divmod(num//21+reflected[length], 2)
        assert not rem and counts[length, 0]+counts[length, 1] == num*21*orders
    assert sum(source_sets.values()) == comb(21, 11) and sum(bracelets.values()) == 8524
    assert tuple(bracelets[w] for w in ELEVEN_WIDTHS) == (1, 1001, 365)
    explicit = tuple(sum(counts[w, p] for w in ELEVEN_WIDTHS) for p in (0, 1))
    covered = tuple(sum(counts[w, p] for w in source_sets if w == 2 or w >= 6) for p in (0, 1))
    assert sum(explicit) == 1453274861409 and sum(covered) == 1606476708207
    for w in sorted(source_sets):
        print('Longest run', w, 'bracelets', bracelets[w], 'even', counts[w, 0], 'odd', counts[w, 1])
    print('Widths 2, 6 and 7, even', explicit[0], 'odd', explicit[1], flush=True)
    print('Width 2 or at least 6, even', covered[0], 'odd', covered[1], flush=True)
    assert tuple(sum(counts[w, sign] for w in (3,4,5)) for sign in (0,1)) == (
        3695149788183, 3695500142838)
    assert tuple(sum(counts[w, sign] for w in source_sets) for sign in (0,1)) == (
        4498689057534, 4498437581694)
    for length, gaps in ((3,(3,3,3,3,3)), (4,(1,3,3,4,4)), (5,(1,1,4,4,5))):
        board, b, _ = layout((1,0,3,2,5,4), (1,2,3,4,6), gaps, 7)
        cuts = [i for i in range(21) if board[i] != (board[i-1]+1) % 21]
        assert b == 10 and len(cuts) == 11
        assert max((v-u) % 21 for u,v in zip(cuts,cuts[1:]+cuts[:1])) == length
        assert sum(outgoing_counts(minimum_lift(board))) == 107
    print('Odd witnesses at adjacent distance 107 for longest lengths 3, 4 and 5', flush=True)


def verify_twelve_pairs():
    orders = run_orders(12)
    assert orders == 13469897
    signs = [0,0]
    bracelets = set()
    for triple in combinations(range(12), 3):
        mask = sum(1 << i for i in triple)
        difference = order_difference(12, mask)
        even, remainder = divmod(orders+difference, 2)
        assert not remainder
        signs[0] += even
        signs[1] += orders-even
        bracelets.add(min(tuple(sorted((d*i+j) % 12 for i in triple))
                          for j in range(12) for d in (-1,1)))
    counts = tuple(divmod(c*21*21,12) for c in signs)
    assert counts == ((51969758778,0), (56934358467,0))
    assert len(bracelets) == TWELVE_PAIRS[0] and sum(signs) == orders*comb(12,3)
    # Cross-check signed inclusion-exclusion at an even run count against every board.
    control = Counter()
    for board in permutations(range(7)):
        cuts = [i for i in range(7) if board[i] != (board[i-1]+1) % 7]
        if len(cuts) == 4:
            width = max((b-a) % 7 for a,b in zip(cuts,cuts[1:]+cuts[:1]))
            parity = sum(x > y for i,x in enumerate(board) for y in board[i+1:]) % 2
            control[width,parity] += 1
    assert counts_by_longest(7,4) == control
    print('Twelve runs, maximum width two, bracelets', len(bracelets), 'even', counts[0][0],
          'odd', counts[1][0], flush=True)


def profile_census(length):
    """One long run, with every other run a pair or a singleton."""
    k=12
    pairs=21-length-(k-1)
    singletons=k-1-pairs
    orders=run_orders(k)
    signs=[0,0]
    bracelets=set()
    for singles in combinations(range(1,k),singletons):
        mask=sum(1<<i for i in singles) | (length%2)
        diff=order_difference(k,mask)
        e,r=divmod(orders+diff,2)
        assert r==0
        signs[0]+=e
        signs[1]+=orders-e
        bracelets.add(min(singles,tuple(sorted(k-i for i in singles))))
    counts=tuple(c*21*21 for c in signs)
    assert sum(counts)==comb(11,singletons)*441*orders
    if length==3:
        assert (len(bracelets),*counts)==(170,984281795910,975992314500)
    print('Twelve runs, one width',length,'pairs',pairs,'singletons',singletons,
          'bracelets',len(bracelets),'even and odd',*counts,flush=True)
    return len(bracelets),counts


def one_long_run_counts():
    short=counts_by_longest(21,12)
    total=[short[2,0],short[2,1]]
    for length in range(3,11):
        _,counts=profile_census(length)
        for sign in (0,1):total[sign]+=counts[sign]
        if length<5:continue
        gaps=(1,)*(length-5)+(2,)*(10-length)+(length,)
        p,b,_=layout((1,0,3,2,5,4),range(1,7),gaps,7)
        cuts=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
        widths=sorted((j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1]))
        assert len(widths)==12 and widths[-2]<=2 and widths[-1]==length
        assert b==10 and sum(outgoing_counts(minimum_lift(p)))==107
        assert sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2==1
    assert total==[5454133687926,5442218261151]
    print('Twelve runs with at most one width above two, even and odd',*total,flush=True)


def verify_physical(tables, workers, work, eleven, longest=None, twelve=False, profile=None):
    tables = tables.resolve()
    environment = prepare_physical(tables, {37, 38}, False, work)
    program = work/'ten-runs'
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread', '-I'+str(PROJECT),
                    str(PROJECT/'verify_twentyone_ten_runs.cpp'), str(work/'signed-hall-terminal.cpp'),
                    '-o', str(program)], check=True)
    subprocess.run([str(program), '--check-neighbors'], check=True)

    odd_graph,even_graph=work/'graph37',work/'graph38'
    if profile:
        from verify_twentyone_geodesic_trace import graphs
        refined=work/'refined'
        refined.mkdir()
        graphs(refined)
        odd_graph,even_graph=refined/'fixed37',refined/'fixed38'
        options,runs=['--twelve-profile',*map(str,profile)],12
    elif twelve:
        options, runs = ['--twelve-pairs'], 12
    elif longest:
        options, runs = ['--eleven-remaining', str(longest)], 11
    elif eleven:
        options, runs = ['--eleven-lengths'], 11
    else:
        options, runs = [], 10
    pattern = REPORT.replace('travel',r'straight (\d+) travel') if longest or twelve or profile else REPORT

    def shard(index):
        result = subprocess.check_output([str(program), str(odd_graph), str(even_graph),
                                          str(workers), str(index), *options],
                                         cwd=work, env=environment, text=True)
        rows = result.splitlines()
        assert not any(row.startswith('Open') for row in rows)
        summary = [re.fullmatch(pattern, row) for row in rows if row.startswith('Subset representatives')]
        assert len(summary) == 1 and summary[0]
        subsets, orders, *counts = map(int, summary[0].groups())
        assert orders == run_orders(runs) and counts[0] == subsets*orders and counts[-1] == 0
        print('Completed part', index+1, 'of', workers, 'with', counts[-2], 'physical tests', flush=True)
        return (subsets, *counts)

    with ThreadPoolExecutor(workers) as pool:
        totals = tuple(map(sum, zip(*pool.map(shard, range(workers)))))
    if longest or twelve or profile:
        expected=TWELVE_PROFILES[tuple(profile)] if profile else (TWELVE_PAIRS if twelve else REMAINING_TOTALS[longest])
        assert totals == expected
        assert totals[1] == totals[0]*run_orders(runs)
        assert 21*(totals[2]-totals[3]-totals[4]) == sum(totals[5:9]) and totals[-1] == 0
    elif eleven:
        assert totals == ELEVEN_TOTALS and totals[1] == totals[0]*run_orders(11)
        assert 21*(totals[2]-totals[3]-totals[4]) == sum(totals[5:8]) and totals[-1] == 0
    else:
        assert totals == TOTALS
    print('Exhaustive totals', *totals, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--workers', type=int, default=1)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--eleven-remaining',type=int,choices=(3,4,5),metavar='LENGTH')
    group.add_argument('--eleven-lengths', action='store_true', help='check longest run 2, 6 or 7 at eleven runs')
    group.add_argument('--twelve-pairs', action='store_true', help='check twelve runs with longest run two')
    group.add_argument('--twelve-profile', type=int, nargs=2, metavar=('LONGEST','SECOND'))
    args = parser.parse_args()
    if args.twelve_profile and tuple(args.twelve_profile) not in TWELVE_PROFILES:
        parser.error('Choose a certified twelve-run profile.')
    if not 1 <= args.workers <= TOTALS[0]:
        parser.error('Choose a positive worker count no larger than the number of boundary bracelets.')
    if args.twelve_profile:
        bracelets,_=profile_census(args.twelve_profile[0])
        assert bracelets==TWELVE_PROFILES[tuple(args.twelve_profile)][0]
        if tuple(args.twelve_profile)==(5,2):one_long_run_counts()
    elif args.twelve_pairs:
        verify_twelve_pairs()
    elif args.eleven_lengths or args.eleven_remaining:
        verify_eleven_counts()
    else:
        verify_counts()
    if args.replay:
        with TemporaryDirectory() as directory:
            verify_physical(args.replay, args.workers, Path(directory), args.eleven_lengths,
                            args.eleven_remaining, args.twelve_pairs, args.twelve_profile)
