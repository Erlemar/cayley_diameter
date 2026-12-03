"""Check the travel certificates for all joint exceptional rotations on 21 sites."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import os
import re
import subprocess

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_geodesic_trace import literal_marks
from verify_twentyone_window_travel import reflect


N = 21
# Clockwise gaps, weights at phases (0, a, a+b), and maximal weighted cost of one label.
TRIPLE_BOUNDS = {
    (3, 9, 9): ((1, 1, 2), 23),
    (4, 8, 9): ((2, 2, 3), 41),
    (5, 7, 9): ((2, 1, 2), 29),
    (5, 8, 8): ((2, 2, 3), 40),
    (6, 6, 9): ((2, 1, 2), 28),
    (6, 7, 8): ((3, 2, 3), 47),
    (7, 7, 7): ((1, 1, 1), 17),
}


def distance(value):
    return min(value % N, -value % N)


def pair_bounds():
    for gap in range(1, 11):
        values = [distance(x) + distance(x + gap) for x in range(N)]
        assert max(values) == N - gap
    # For separation eight, one site on the short open arc consumes five
    # units of the sum. Otherwise the sum of the representatives is a multiple of 21.
    for x in range(14, N):
        assert distance(x) + distance(x + 8) == 8
    for x in range(14):
        assert distance(x) <= x and distance(x + 8) <= 13 - x
    assert N * 13 - 5 < 2 * 135
    assert all(not (135 <= v <= 13*N - 135) for v in range(0, N*N + 1, N))


def triples(diameter, low):
    checked = set()
    for a, b, c in combinations(range(N), 3):
        gaps = tuple(sorted((b-a, c-b, N+a-c)))
        if max(map(distance, gaps)) > diameter or N-max(gaps) <= diameter:
            continue
        weights, expected = TRIPLE_BOUNDS[gaps]
        phases = (0, gaps[0], gaps[0]+gaps[1])
        best = max(sum(w*distance(x+t) for w, t in zip(weights, phases)) for x in range(N))
        assert best == expected and N * best < low * sum(weights)
        checked.add(gaps)
    assert checked == (set(TRIPLE_BOUNDS) if diameter == 9 else {(7, 7, 7)})
    return len(checked)


def witness(swaps, base, low, high, expected):
    permutation = list(range(N))
    for a, b in swaps:
        assert permutation[a] == a and permutation[b] == b
        permutation[a], permutation[b] = b, a
    assert len(swaps) % 2 == (low == 124)
    travel = [sum(distance(p+base+t-i) for i, p in enumerate(permutation)) for t in range(N)]
    assert [i for i, w in enumerate(travel) if low <= w <= high] == list(range(expected))
    return travel[:expected]


def check_literal(work, native):
    n, h = 9, 4
    rng = Random(481)
    masks = [sum(1 << i for i in c) for c in combinations(range(n), h)]
    rng.shuffle(masks)
    order = {m: i for i, m in enumerate(masks)}
    links = {}
    ends = {}
    graph, edges, marks = (work/name for name in ('nine-graph', 'nine-edges', 'nine-marks'))
    with graph.open('w') as g, edges.open('w') as e:
        for m in masks:
            red = [i for i in range(n) if m >> i & 1]
            blue = [i for i in range(n) if not (m >> i & 1)]
            links[m] = sum(1 << i for i in blue if rng.randrange(60))
            for a in red:
                ends[m, a] = sum(1 << i for i in red if i != a and rng.randrange(60))
            print(m, order[reflect(n, h, m)], links[m], *(ends[m, a] for a in red), file=g)
            slides = [sum(1 << i for i in blue if rng.randrange(60)) for a in red]
            print(m, *slides, file=e)
    literal_marks(n, masks, links, ends, marks, keep_denominator=50)
    log = subprocess.check_output([native, '--literal', graph, edges, marks], text=True)
    rows = [r for r in log.splitlines() if r.startswith('Literal ')]
    expected = ((2135,2292),(1824,1737),(1717,2322))
    assert rows == [f'Literal nine-site boards {total} sign {sign} phases {1+(1 << d)}'
                    for d, counts in enumerate(expected, 1) for sign, total in enumerate(counts)]
    print(*rows, sep='\n', flush=True)


# The native program checks all roots. The counts retain repeated minima.
PAIRS = {
    37: (9, (46387,439949,846934,108655,244637), (263591,131848,10163)),
    38: (7, (8947,69256,163274,22340,51259), (656621,328413,56425)),
}


def replay(work, graphs, tables, caps, with_literal):
    project = Path(__file__).resolve().parent
    if graphs:
        native, env = build_physical_search(tables, work, 'verify_twentyone_paired_rotations.cpp')
    else:
        native = work/'paired-rotations'
        stub = work/'unused-terminal.cpp'
        stub.write_text('bool covered_sharp_board(const int*,int){throw "unexpected physical terminal";}\n')
        subprocess.run([os.environ.get('CXX','c++'), '-O3', '-std=c++17',
                        project/'verify_twentyone_paired_rotations.cpp', stub, '-o', native], check=True)
    if with_literal:
        check_literal(work, native)
    if not graphs:
        return
    for cap in caps:
        d, sizes, counts = PAIRS[cap]
        log = subprocess.check_output([native, str(cap), graphs.resolve(), str(d), '0', str(1 << 30)],
                                      cwd=work, env=env, text=True)
        marked = next(row for row in log.splitlines() if row.startswith('Marked '))
        assert tuple(map(int, re.findall(r'\d+', marked))) == (1+(1 << d), *sizes)
        last = log.splitlines()[-1]
        match = re.fullmatch(r'Physical (\d+) shifts 0 (\d+) roots 0 (\d+) of (\d+) visits ([\d ]+) signed (\d+) charts (\d+) proven (\d+)', last)
        assert match
        c, shift, num, den, visits, signed, charts, proven = match.groups()
        assert tuple(map(int,(c,shift,num,den))) == (cap,d,sizes[3],sizes[3])
        depths = list(map(int, visits.split()))
        assert len(depths) == 22 and (depths[-1], int(signed), int(charts)) == counts and charts == proven
        print(marked, last, sep='\n', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    pair_bounds()
    for diameter, low in ((9, 124), (7, 135)):
        print('Interval width', diameter+1, 'weighted triple types', triples(diameter, low))
    odd = [(i, i+4) for i in range(4)] + [(8, 12)]
    even = [(j+k, j+k+3) for j in range(3) for k in (0, 6, 12)][:-1]
    print('Odd travel witness', witness(odd, 6, 124, 183, 10))
    print('Even travel witness', witness(even, 7, 135, 179, 8))
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--literal', action='store_true', help='compare six complete nine-site searches')
    parser.add_argument('--replay', type=Path, metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables', type=Path, metavar='PHYSICAL_TABLE_DIRECTORY')
    parser.add_argument('--budget', type=int, choices=tuple(PAIRS))
    args = parser.parse_args()
    if bool(args.replay) != bool(args.tables) or (args.budget and not args.replay):
        parser.error('Supply --replay and --tables together for a signed physical replay.')
    if args.literal or args.replay:
        with TemporaryDirectory() as tmp:
            replay(Path(tmp), args.replay, args.tables, (args.budget,) if args.budget else PAIRS, args.literal)
