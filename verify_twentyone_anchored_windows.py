"""Check the offset-dependent 21-site run bounds and replay their complete mask searches."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from math import comb, factorial
from pathlib import Path
from random import Random
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_ten_runs import counts_by_longest
from verify_six_long_runs import layout
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_single_site import turn


# Sufficient run length for each unsigned physical displacement, starting at zero.
WIDTHS = {
    37: (3, 3, 3, 3, 3, 4, 4, 5, 6, 7, 7),
    38: (3, 3, 3, 3, 3, 3, 4, 4, 5, 6, 7),
}
VISITS = {
    37: (23971656, 13932451, 7861414, 5115433, 6931591, 439249, 7841367, 3833814, 3928258),
    38: (1190473, 571118, 271900, 151429, 188470, 987882, 63553, 2339651, 3590544, 4267211),
}


# Searches using the independently established (671) row. In the eleven-run
# mode a matching bounds how many rank joins can survive the unassigned sites.
ADDITIONAL = {
    'known-runs': {(37,3,5): (35136324,0),(38,6,10): (25702101,0)},
    'inverse-windows': {(37,3,5): (31849155,0),(38,6,10): (24276114,0)},
    'eleven-joins': {(38,3,6): (3056576,0),(38,3,7): (12093386,0),
                     (38,3,8): (63235042,0),(37,5,8): (24035182,0),
                     (38,5,9): (16353106,0),(38,5,10): (52799900,0)},
    'twelve-joins': {(37,6,9): (58210816,0),(38,6,10): (18181431,0)},
    'twelve-tight': {(37,6,9): (57285617,0)},
}


def jobs():
    return [(cap, width, offset) for cap, widths in WIDTHS.items()
            for offset, width in enumerate(widths) if width < 7]


def patterns_and_counts():
    straight = {cap: {tuple((i+d)%21 for i in range(widths[min(d, 21-d)]))
                      for d in range(21)} for cap, widths in WIDTHS.items()}
    even = straight[38].copy()
    for start in range(21):
        for direction in (-1, 1):
            move = list(range(21))
            turn(move, start, 4, direction)
            for sites in straight[37]:
                even.add(tuple(move[v] for v in sites))
                # A turn supported within the prescribed ranks can also be paid for.
                if start+4 <= len(sites):
                    even.add(tuple(sites[i] for i in move[:len(sites)]))
    even = {p for p in even if all(p[:j] not in even for j in range(1, len(p)))}
    assert Counter(map(len, even)) == {3: 85, 4: 43, 5: 24, 6: 30, 7: 76}
    for patterns, expected in [(straight[37], 576129701061195120), (even, 4364044293211218000)]:
        one = sum(factorial(21-len(sites))//2 for sites in patterns)
        overlaps = 0
        for shift in range(1, 11):
            translated = [{(i+shift)%21: (v+shift)%21 for i, v in enumerate(sites)}
                          for sites in patterns]
            for sites in patterns:
                first = dict(enumerate(sites))
                for second in translated:
                    union = first | second
                    if (all(union[i] == v for i, v in first.items()) and
                            len(set(union.values())) == len(union)):
                        overlaps += factorial(21-len(union))//2
        lower = 21*(one-overlaps)
        assert lower == expected
        print('Distinct local patterns', len(patterns), 'one starting rank', one,
              'all starting ranks, lower bound', lower, flush=True)


def check():
    # Check the signed census for one prescribed starting rank. Its site
    # distinguishes the offsets, and the exterior has both parities equally often.
    for cap, widths in WIDTHS.items():
        direct = sum(factorial(21-widths[min(d, 21-d)])//2 for d in range(21))
        assert direct == sum((1+(d > 0))*factorial(21-h)//2 for d, h in enumerate(widths))
        print('Budget', cap, 'widths', *widths, 'labeled boards for one starting rank', direct,
              flush=True)
    # Compare all successive bitmask updates with direct windows on complete boards.
    rng = Random(671)
    for _ in range(2000):
        sites = list(range(21))
        rng.shuffle(sites)
        interval = lambda o: sum(1 << sites[(o+j)%21] for j in range(10))
        for direction in (-1, 1):
            mask = interval(0)
            for j in range(1, 11):
                origin = direction*j
                old, new = ((origin-1, origin+9) if direction > 0 else (origin+10, origin))
                drop, add = 1 << sites[old%21], 1 << sites[new%21]
                assert mask & drop and not mask & add
                mask ^= drop | add
                assert mask == interval(origin)
        root = interval(0)
        for o in range(21):
            inverse = sum(1<<rank for rank,site in enumerate(sites) if (site-o)%21 < 10)
            arc = sum(1<<((o+j)%21) for j in range(10))
            assert (root & arc).bit_count() == (inverse & 1023).bit_count()
    patterns_and_counts()


def twelve_six_counts():
    census=counts_by_longest(21,12)
    counts=tuple(census[6,s] for s in (0,1))
    assert counts==(2972732975541,2973431826036)
    assert tuple(sum(v for (w,s),v in census.items() if w>=6 and s==p) for p in (0,1))==(4053938833665,4054467713940)
    p,b,_=layout((1,0,3,2,5,4),(1,2,3,4,5,6),(1,2,2,2,2,6),7)
    cuts=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
    widths=[(j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1])]
    assert b==10 and len(widths)==12 and max(widths)==6 and widths.count(6)==1
    assert sum(outgoing_counts(minimum_lift(p)))==107
    print('Twelve runs, longest six, even and odd',*counts,
          'odd witness adjacent distance 107',flush=True)


def replay(tables, workers, work, mode=None, case=None):
    program, environment = build_physical_search(tables, work, 'verify_twentyone_anchored_windows.cpp')
    graph_prefix=work/'graph'
    if mode=='twelve-tight':
        from verify_twentyone_geodesic_trace import graphs
        refined=work/'refined'
        refined.mkdir()
        graphs(refined)
        graph_prefix=refined/'fixed'

    def certify(job):
        cap, width, offset = job
        output = subprocess.check_output([str(program), str(cap), str(graph_prefix)+str(cap),
                                          str(width), *(['--'+mode] if mode else []), str(offset)],
                                         cwd=work, env=environment, text=True)
        reports = [line for line in output.splitlines() if line.startswith('Anchor ')]
        assert len(reports) == 1
        match = re.fullmatch(r'Anchor (\d+) (\d+) (\d+) masks (\d+) nodes (\d+) terminals (\d+)',
                             reports[0])
        assert match
        actual, h, e, masks, nodes, terminals = map(int, match.groups())
        assert (actual, h, e) == job and masks == comb(21-h, 10-h)
        expected = ADDITIONAL[mode][job] if mode else (VISITS[cap][e],0)
        assert (nodes,terminals) == expected
        print(reports[0], flush=True)
        return nodes, terminals

    with ThreadPoolExecutor(workers) as pool:
        chosen = sorted(ADDITIONAL[mode]) if mode else jobs()
        if case:
            assert tuple(case) in chosen
            chosen = [tuple(case)]
        results = list(pool.map(certify, chosen))
    print('Complete signed searches', len(results), 'visits and physical terminals',
          *map(sum, zip(*results)), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--additional',choices=ADDITIONAL)
    parser.add_argument('--case',type=int,nargs=3,metavar=('BUDGET','WIDTH','OFFSET'))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Choose a positive number of workers.')
    check()
    if args.additional and args.additional.startswith('twelve'):
        twelve_six_counts()
    if args.replay:
        with TemporaryDirectory() as directory:
            replay(args.replay, args.workers, Path(directory), args.additional,args.case)
