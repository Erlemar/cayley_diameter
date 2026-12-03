"""Count long increasing runs at 21 sites and replay the signed arbitrary-exterior test."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import comb, factorial
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_odd_frontier import ARCHIVES, NINE, extract_hall, link_marked_prices
from verify_twentyone_ten_runs import counts_by_longest, run_orders
from verify_twentyone_travel_ranges import PROJECT, prepare_physical
from wrapped4_general import minimum_lift, outgoing_counts


def check_witnesses():
    for cycles, length in [(((0, 5, 13),), 108), (((0, 1), (2, 5, 13)), 107)]:
        p = list(range(21))
        for cycle in cycles:
            for i, site in enumerate(cycle):
                p[site] = cycle[(i+1) % len(cycle)]
        p = [(v+10) % 21 for v in p]
        cuts = [i for i in range(21) if p[i] != (p[i-1]+1) % 21]
        assert max((b-a) % 21 for a, b in zip(cuts, cuts[1:]+cuts[:1])) == 7
        assert sum(outgoing_counts(minimum_lift(p))) == length
        assert length//3+length % 3 == (37 if length % 2 else 36)


def count():
    check_witnesses()
    total = [21, 0]  # The 21 rotations have no broken joins.
    exact = [0, 0]
    six = [0, 0]
    for k in range(3, 17):
        census = counts_by_longest(21, k)
        long = [sum(value for (w, sign), value in census.items() if w >= 7 and sign == p)
                for p in (0, 1)]
        short_widths = sum((-1)**j * comb(k, j) * comb(20-6*j, k-1)
                           for j in range((21-k)//6+1))
        assert sum(long)*k == 21**2*run_orders(k)*(comb(20, k-1)-short_widths)
        for p in (0, 1):
            total[p] += long[p]
            exact[p] += census[7, p]
            six[p] += census[6, p]
    assert total == [17849727816501,17849727816627] and exact == [16582289916276,16582289916423]
    assert six == [251266412110560,251266412110413]
    assert [total[p]+six[p] for p in (0, 1)] == [269116139927061,269116139927040]
    print('Longest at least seven, even', total[0], 'odd', total[1], 'total', sum(total), flush=True)
    print('Longest exactly seven, even', exact[0], 'odd', exact[1], 'total', sum(exact), flush=True)
    print('Longest at least six, even', total[0]+six[0], 'odd', total[1]+six[1], flush=True)
    print('Longest exactly six, even', six[0], 'odd', six[1], flush=True)
    print('Five prescribed consecutive ranks, eleven offsets, labeled boards', 11*factorial(16), flush=True)


def build_physical_search(tables, work, source):
    tables = tables.resolve()
    assert sha256((PROJECT/NINE).read_bytes()).hexdigest() == ARCHIVES[NINE]
    extract_hall(work)
    environment = prepare_physical(tables, {37, 38}, False, work)
    link_marked_prices(tables, work)
    program = work/'physical-search'
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread',
                    '-I'+str(PROJECT), '-I'+str(work), str(PROJECT/source),
                    str(work/'signed-hall-screen.cpp'), str(work/'signed-hall-terminal.cpp'),
                    '-o', str(program)], check=True)
    return program, environment


def replay(tables, workers, work, baseline):
    program, environment = build_physical_search(tables, work, 'verify_twentyone_agreeing_run.cpp')
    central = [(37, 7, 10, 11)] if baseline else [(37, 7, 10, 11, i) for i in range(7)]
    jobs = central + [(37, 7, 0, 10), (38, 7, 0, 11), (37, 5, 0, 6), (38, 5, 0, 6)]
    expected = {(37, 7, 10, 11): (24800731, 750),
                (37, 7, 0, 10): (1512496, 0), (38, 7, 0, 11): (492763, 0),
                (37, 5, 0, 6): (26378, 0), (38, 5, 0, 6): (26208, 0)}
    central_counts = [(4246095, 161), (4358154, 158), (1963546, 68), (2050961, 48),
                      (3109620, 43), (3041776, 26), (3608779, 84)]
    expected.update({(37, 7, 10, 11, i): v for i, v in enumerate(central_counts)})

    def check(job):
        cap, length, start, stop, *subset = job
        output = subprocess.check_output([str(program), str(cap), str(work/f'graph{cap}'),
                                          str(length), str(start), str(stop), *map(str, subset)],
                                         text=True, cwd=work, env=environment)
        reports = {}
        for line in output.splitlines():
            assert not line.startswith('Open')
            if length == 5:
                m = re.fullmatch(r'Five (\d+) (\d+) masks (\d+) trials (\d+)', line)
                if m:
                    actual, offset, masks, visits = map(int, m.groups())
                    assert actual == cap and masks == comb(16, 5) and visits >= masks
                    reports[offset] = (visits, 0)
            else:
                m = re.fullmatch(r'Seven (\d+) (\d+) visits ([0-9 ]+) terminals (\d+) open (\d+)', line)
                if m:
                    actual, offset, raw, terminals, pending = m.groups()
                    nodes = list(map(int, raw.split()))
                    assert int(actual) == cap and len(nodes) == 15 and nodes[0] == 1
                    assert nodes[-1] >= int(terminals) and not int(pending)
                    reports[int(offset)] = (sum(nodes), int(terminals))
        assert set(reports) == set(range(start, stop))
        visits, terminals = map(sum, zip(*reports.values()))
        assert (visits, terminals) == expected[job]
        print('Replayed', job, 'visits', visits, 'physical terminals', terminals, flush=True)
        return length, visits, terminals

    with ThreadPoolExecutor(workers) as pool:
        results = list(pool.map(check, jobs))
    for length in (5, 7):
        totals = [r[1:] for r in results if r[0] == length]
        print('Complete signed replay, run length', length, 'visits and physical terminals',
              *map(sum, zip(*totals)), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--baseline', action='store_true',
                        help='omit the earlier geometric theorems in the central odd search')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Choose a positive number of workers.')
    count()
    if args.replay:
        with TemporaryDirectory() as directory:
            replay(args.replay, args.workers, Path(directory), args.baseline)
