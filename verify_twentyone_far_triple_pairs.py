"""Verify the upper bound 38 for even 21-site boards with at least two straight triple starts."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import product
from math import factorial
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_partial_adjacent_maxima import farthest
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rank_turn_counts import build
from verify_twentyone_two_runs import representatives
from verify_twentyone_twelve_packets import GRAPH_DIGESTS, file_hash
from wrapped4_general import minimum_lift, outgoing_counts

HERE = Path(__file__).resolve().parent
FAR = (9, 10, 11, 12)
OPPOSITE = {9: (156886163836668, 156886163836668), 10: (180651271447437, 180651271447353)}


def arrows(d, r, e):
    return [tuple(((s+i) % 21, (s+i+shift) % 21) for i in range(3)) for s, shift in ((0, d), (r, e))]


def orbit(key):
    rows = arrows(*key)
    result = set()
    for inverse, reverse in product((False, True), repeat=2):
        blocks = []
        for row in rows:
            points = [(b, a) if inverse else (a, b) for a, b in row]
            if reverse:
                points = [(-a % 21, -b % 21) for a, b in reversed(points)]
            assert all((a+i) % 21 == x and (b+i) % 21 == y
                       for (a, b) in points[:1] for i, (x, y) in enumerate(points))
            blocks.append(points[0])
        for (u, x), (v, y) in (blocks, reversed(blocks)):
            result.add(((x-u) % 21, (v-u) % 21, (y-v) % 21))
    return result


def geometry():
    raw = set()
    for d, r, e in product(FAR, range(21), FAR):
        points = sum((list(t) for t in arrows(d, r, e)), [])
        if len({x for x, _ in points}) == len({y for _, y in points}) == 6:
            raw.add((d, r, e))
    groups = defaultdict(dict)
    unseen = raw.copy()
    while unseen:
        key = min(unseen)
        locations = orbit(key)
        assert locations <= unseen and key == min(locations)
        unseen -= locations
        groups[key[0], key[2]][key] = locations
    assert sorted(key for rows in groups.values() for key in rows) == [
        (d,r,e) for d,r,e in representatives(38, 3, 3) if d in FAR and e in FAR]
    assert [len(groups[p]) for p in sorted(groups)] == [8,8,7,7,8,8]
    return groups


def ledger(groups):
    data = defaultdict(dict)
    for row in (HERE / 'twentyone_far_triple_pair_searches.tsv').read_text().splitlines()[1:]:
        d, r, e, mode, *values = row.split()
        key = tuple(map(int, (d, r, e)))
        pair = key[0], key[2]
        assert key in groups[pair] and key not in data[pair] and mode in ('domains','rank','projection')
        stats = tuple(map(int, values))
        assert len(stats) == 5 and min(stats) >= 0 and stats[-2:] == (0, 0)
        data[pair][key] = mode, stats
    assert set(data) == set(groups)
    assert sum(map(len, data.values())) == 46
    assert sum(len(orbit) for g in groups.values() for orbit in g.values()) == 236
    for pair, rows in sorted(data.items()):
        assert rows.keys() == groups[pair].keys(), 'The receipt must cover the entire claimed displacement class'
        totals = tuple(map(sum, zip(*(stats for _, stats in rows.values()))))
        count = sum(len(z) for z in groups[pair].values())
        print('Displacement representatives', pair, 'anchored placements', count, 'orbits', len(rows),
              'raw', totals[0], 'masks', totals[1], 'visits', totals[2], 'final charts', totals[3], flush=True)
    for pair, expected in (((9,9),108), ((9,10),107), ((9,11),105), ((9,12),102),
                           ((10,10),110), ((10,11),107)):
        assert pair in data
        for location in set.union(*groups[pair].values()):
            pairs = sum((list(row) for row in arrows(*location)), [])
            length, p = farthest(21, pairs)
            assert length == expected and sum(outgoing_counts(minimum_lift(p))) == length
    return data


def check_multiplicities(work):
    source = HERE/'twentyone_straight_triple_multiplicities.tsv'
    rows = [tuple(map(int,line.split())) for line in source.read_text().splitlines()[1:]]
    exe = build(work,'verify_straight_triple_multiplicities')
    output = subprocess.check_output([exe],text=True).splitlines()
    assert output[0] == 'Checked complete signed spectra at seven small-board shifts'
    assert [tuple(map(int,line.split())) for line in output[1:]] == rows
    for shift, expected in ((9,(7314187171475354,7314187171475016)),
                            (10,(7334665504427627,7334665504426953))):
        totals = [row for row in rows if row[0] == shift]
        assert [row[1] for row in totals] == list(range(22))
        assert all(sum(row[k] for row in totals)==factorial(21)//2 for k in range(2,6))
        assert all(sum(row[1]*row[k] for row in totals)==(1 if k<4 else 2)*21*factorial(18)//2
                   for k in range(2,6))
        single = [sum(row[2+p] for row in totals[1:]) for p in range(2)]
        either = [sum(row[4+p] for row in totals[1:]) for p in range(2)]
        assert tuple(2*a-b for a,b in zip(single,either)) == OPPOSITE[shift]
        assert tuple(sum(row[4+p] for row in totals[2:]) for p in range(2)) == expected
        print('At least two triple starts at absolute shift',shift,'even and odd',*expected,flush=True)
    profiles = build(work,'verify_twentyone_join_profiles')
    data = subprocess.check_output([profiles,'--profiles'], text=True).splitlines()
    counts = [0,0]
    single_thirteen = 0
    starts = Counter()
    for line in data:
        if not line.startswith('Profile '):
            continue
        parts = line.split()
        profile = tuple(map(int,parts[1:-4]))
        # The all-joined board has 21 starts, and only the bucket >= 2 matters here.
        count = min(2, sum(max(w-2, 0) for w in profile))
        starts[count] += int(parts[-3])
        if profile.count(3)==1 and max(profile)==3:
            counts[0] += int(parts[-3])
            counts[1] += int(parts[-1])
            if len(profile) >= 13:
                single_thirteen += int(parts[-3])
    assert counts == [1199654245942394508,1199654245943347068]
    assert counts[0] == 21*57126392663923548
    print('Unique maximal triple at one prescribed shift, even boards',counts[0]//21,flush=True)
    assert sum(starts.values()) == factorial(21)//2
    assert starts == {0:24244161481796081364,1:counts[0],2:101655358116244128}
    assert single_thirteen == 1199653250214894300 == 21 * 57126345248328300
    print('Single triple at one prescribed displacement, even sign, at least thirteen runs',
          single_thirteen // 21, flush=True)
    with_nine = sum(row[4] for row in rows if row[0]==9 and row[1]>=1)
    with_second = with_nine-2*(counts[0]//21)
    assert (with_nine,with_second)==(126656154875818682,12403369547971586)
    print('Even boards with a magnitude-nine triple and any second start',with_second,flush=True)
    print('Even boards by zero, one, or at least two straight triple starts',
          *[starts[i] for i in range(3)],flush=True)


def replay(graphs, tables, work, records, selected):
    for b, hashes in GRAPH_DIGESTS.items():
        g = graphs / f'priority-projected{b}'
        assert (file_hash(g), file_hash(g.with_suffix('.bin'))) == hashes
    groups = defaultdict(list)
    for key, (mode, stats) in sorted(records.items()):
        if not selected or key == selected:
            groups[mode].append((key, stats))
    assert groups
    for mode, rows in groups.items():
        directory = work / mode
        directory.mkdir()
        projection = mode == 'projection'
        src = 'verify_twentyone_far_triple_pairs.cpp' if projection else 'verify_twentyone_two_runs.cpp'
        exe, env = build_physical_search(tables, directory, src)
        graph = graphs / 'priority-projected38'
        flag = '--two-triples-domains' if mode == 'domains' else '--two-triples-neighbor-projection'
        command = [exe, graph] if projection else [exe, '38', graph, '3', '3', flag]
        requests = ''.join(' '.join(map(str, key)) + '\n' for key, _ in rows)
        result = subprocess.check_output(command, input=requests, text=True, env=env, cwd=directory)
        observed = {}
        for line in result.splitlines():
            parts = line.split()
            if not parts or parts[0] not in ('Cell','Pair','TERM','OPEN'):
                continue
            assert parts[0] in ('Cell','Pair') and len(parts) == 15 and parts[1] == '38'
            key = tuple(map(int, parts[2:5]))
            assert parts[5::2] == ['raw','masks','visits','terminals','open'] and key not in observed
            observed[key] = tuple(map(int, parts[6::2]))
        assert observed == dict(rows)
        print('Replayed', len(rows), 'physical searches using', mode, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    p = ArgumentParser(description=__doc__)
    p.add_argument('--graphs', type=Path)
    p.add_argument('--tables', type=Path)
    p.add_argument('--case', type=int, nargs=3)
    args = p.parse_args()
    if bool(args.graphs) != bool(args.tables) or (args.case and not args.graphs):
        p.error('A physical replay requires both graph and price directories.')
    groups = geometry()
    data = ledger(groups)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        census = work / 'census'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')), '-O3', '-std=c++17', '-pthread',
                        '-DWRAPPED4_TRIPLE_SHIFT8_STANDALONE', HERE/'verify_twentyone_far_triple_pairs.cpp',
                        '-o', census], check=True)
        out = subprocess.check_output([census,'--census'], text=True).splitlines()
        assert out[-2:] == [f'Opposite shifts {d} even {a} odd {b}' for d,(a,b) in OPPOSITE.items()]
        print(*out, sep='\n', flush=True)
        check_multiplicities(work)
        if args.graphs:
            records = {key: value for rows in data.values() for key,value in rows.items()}
            replay(args.graphs.resolve(), args.tables.resolve(), work, records,
                   tuple(args.case) if args.case else None)
