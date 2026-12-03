"""All gap lengths with two marked components and up to three wider ordinary components."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_two_surplus_gaps import HERE, NEUTRAL, component, growth_control, read_chart_file


BANK = 'ed7a52441678ea1a77d4d5f44725e71e21f1d8851b8a65371fc07ef0dfd35fc8'
RECEIPT = 'c07ce22939abfa2878a7221736602e752ce765b5fa57d8dbc2224169465d32d6'
TOTALS = {
    (5, 0): (60, 2160, 2176, 8), (5, 1): (210, 45360, 46377, 0),
    (5, 2): (378, 489888, 510391, 0), (5, 3): (420, 3265920, 3521062, 0),
    (6, 0): (85, 3060, 3084, 12), (6, 1): (330, 71280, 72328, 0),
    (6, 2): (698, 904608, 937829, 0), (6, 3): (924, 7185024, 7654752, 0),
}


@cache
def compositions(weight, count):
    if count == 0:
        return ((),) if weight == 0 else ()
    return tuple((j,)+tail for j in range(1, weight-count+2)
                 for tail in compositions(weight-j, count-1))


def patterns(d, t, atoms):
    ids = {v: i for i, v in enumerate(atoms)}
    cases = set()
    for b in range(1, d+4):
        for x in range(1, d+5-b):
            for a, y in product(range(1, b+1), range(1, x+1)):
                for widths in compositions(d+4-b-x, t):
                    ordinary = tuple(ids[component(w+1, 0)] for w in widths)
                    for j in range(t+1):
                        row = (ids[component(b, a)],) + ordinary[:j] + (ids[component(x, y)],) + ordinary[j:]
                        cases.add(min(row[i:]+row[:i] for i in range(len(row))))
    return sorted(cases)


def count(d, t, m, cases):
    n, h = 2*m+d, t+2
    # Anchor one of the two marks. There are m-3 possible splits of the list
    # of ordinary components, independently of their t nonzero excesses.
    weight_choices = 0
    for b in range(1, d+4):
        for x in range(1, d+5-b):
            w = d+4-b-x
            ways = comb(w-1, t-1) if w >= t >= 1 else int(t == w == 0)
            weight_choices += b*x*ways
    numerator = n*(m-3)*comb(m-4, t)*weight_choices
    assert numerator%2 == 0
    by_orbits = 0
    for seq in cases:
        symmetry = sum(seq[i:]+seq[:i] == seq for i in range(h))
        value, rem = divmod(n*comb(m-4-t+h-1, h-1), symmetry)
        assert not rem
        by_orbits += value
    assert by_orbits == numerator//2
    return by_orbits


def verify(args):
    atoms = sorted({component(k, j) for k in range(1, 10) for j in range(k+1)})
    bank, turns, guards = read_chart_file(HERE/'tight_ring_two_mark_sparse_charts.txt.gz', atoms, BANK)
    print('Physical chart bank', len(bank), 'literal turns', turns, 'guarded entries', guards, flush=True)
    payload = (HERE/'tight_ring_two_mark_sparse_receipts.txt.gz').read_bytes()
    assert sha256(payload).hexdigest() == RECEIPT
    receipts = defaultdict(list)
    for row in decompress(payload).decode().splitlines():
        d, t, record = row.split(' ', 2)
        receipts[int(d), int(t)].append(record)
    assert receipts.keys() == TOTALS.keys()
    with TemporaryDirectory() as temporary:
        work = Path(temporary)
        kernel, prices = work/'neutral-gaps', work/'prices'
        if args.replay:
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                            HERE/'verify_tight_ring_two_surplus_gaps.cpp', '-o', kernel], check=True)
            with prices.open('w') as out:
                for seq, (q, k, cost, *_) in bank.items():
                    print(q, k, cost, *seq, file=out)
        for d, t in TOTALS:
            if args.difference and args.difference != d:
                continue
            cases = patterns(d, t, atoms)
            rows = receipts[d, t]
            assert len(cases) == len(rows)
            if args.replay:
                def lane(j):
                    jobs = work/f'jobs-{d}-{t}-{j}'
                    with jobs.open('w') as out:
                        for i in range(j, len(cases), args.workers):
                            print(i, *cases[i], file=out)
                    actual = subprocess.check_output([kernel, prices, jobs, str(atoms.index(NEUTRAL)), '1'], text=True)
                    assert actual.splitlines() == rows[j::args.workers]
                with ThreadPoolExecutor(args.workers) as pool:
                    list(pool.map(lane, range(min(args.workers, len(rows)))))
            bases = visits = small = 0
            for i, row in enumerate(rows):
                tag, *fields = row.split()
                index, base, visited, tiny, unresolved, grown = map(int, fields)
                assert tag == 'Family' and index == i and base == 6**len(cases[i])
                assert visited == base+grown and min(grown, tiny) >= 0 and unresolved == 0
                bases += base
                visits += visited
                small += tiny
            assert (len(cases), bases, visits, small) == TOTALS[d, t]
            for m in (8, 20, 47):
                boards = count(d, t, m, cases)
            print('Difference', d, 'wider ordinary intervals', t, 'kernels, bases, visits, small',
                  *TOTALS[d, t], 'labeled boards at m=47 in one orientation', boards, flush=True)
            if args.growth_controls:
                samples = (cases[0], cases[len(cases)//2], cases[-1])
                replayed = sum(growth_control(atoms, seq, bank) for seq in samples)
                print('Replayed six original and enlarged boards, turns', replayed, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--difference', choices=(5, 6), type=int)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--replay', action='store_true')
    parser.add_argument('--growth-controls', action='store_true')
    options = parser.parse_args()
    if options.workers < 1:
        parser.error('Use at least one worker.')
    verify(options)
