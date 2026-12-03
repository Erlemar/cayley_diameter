"""Verify the all-phase 21-site rotation-travel extension and its signed population."""
from argparse import ArgumentParser
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from verify_twentyone_reflected_travel import axis_count, axis_gaps, union_counts
from verify_twentyone_relative_travel import area_counts
from verify_twentyone_tight_rings import build

CASES = {
    'winding-five': (7305497, 9524856, 5),
    'balanced-sixteen': (39694809, 47728772, 16),
}


def audit_case(folder, name):
    generated, terminals, group = CASES[name]
    rows = (folder / 'generation.txt').read_text().splitlines()
    if group == 5:
        assert rows == ['Winding 5 radius 15 21548657 230506627 0 60648070 162553060 0 7305497 labeled 4840639167']
    else:
        survivor_count = 0
        for length, line in enumerate(rows, 14):
            fields = line.split()
            assert fields[:4] == ['Area', '16', 'length', str(length)]
            counts = list(map(int, fields[4:]))
            assert len(counts) == 7 and min(counts) >= 0
            assert sum(counts) == area_counts(length, 16)[16]
            survivor_count += counts[-1]
        assert len(rows) == 4 and survivor_count == generated

    shards = (generated + 99999) // 100000
    stems = {f'shard-{i:05d}-{cap}' for i in range(shards) for cap in (37, 38)}
    for ext in ('screen', 'prices'):
        assert {f.stem for f in folder.glob('*.' + ext)} == stems
    by_sign = {cap: [0]*5 for cap in (37, 38)}
    for i in range(shards):
        count = 0
        for cap in (37, 38):
            stem = folder / f'shard-{i:05d}-{cap}'
            screen = stem.with_suffix('.screen').read_text().splitlines()
            assert len(screen) == 20
            subtotals = [0]*5
            for j, line in enumerate(screen, 1):
                score, index, *columns = map(int, line.split())
                assert (score, index) == (cap, j) and len(columns) == 5 and min(columns) >= 0
                subtotals = [a+b for a,b in zip(subtotals, columns)]
            prices = stem.with_suffix('.prices').read_text().splitlines()
            assert not any(s.startswith('Open ') for s in prices)
            roots = [list(map(int,s.split()[1:])) for s in prices if s.startswith('Root ')]
            if subtotals[-1]:
                assert roots == [[group, 0, subtotals[-1], 0, 0, 0, 0]]
            else:
                assert not prices
            by_sign[cap] = [a+b for a,b in zip(by_sign[cap], subtotals)]
            count += sum(subtotals)
        assert count == 21 * min(100000, generated - 100000*i)
    expected = {'case': name, 'generated': generated, 'phases': 21*generated,
                'physical_terminals': terminals, 'open': 0}
    assert json.loads((folder / 'summary.json').read_text()) == expected
    assert sum(v[-1] for v in by_sign.values()) == terminals
    for cap, v in by_sign.items():
        print(name, 'cap', cap, 'phases by proof', *v, flush=True)
    return expected


def census():
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        count = build('verify_relative_circular_travel_counts', work)
        gaps = build('verify_circular_travel_axis_gaps', work)
        single = axis_count(count, 21, 32, '0')
        adjacent = axis_count(count, 21, 32, '01')
        hist, returns = axis_gaps(gaps, 21, 32)
        assert single == [105945520325, 105945302300] and adjacent == [10885230574, 10885406104]
        assert hist == 160323 and returns == [[2,0,0,0], [3,0,0,0]]
        union = union_counts(21, single, adjacent, returns)
        print('All rotations through travel 32, even and odd', *union, flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--receipts', type=Path, help='directory containing the two original CASE-output folders')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Enable assertions.')
    census()
    if args.receipts:
        rows = [audit_case(args.receipts/(name+'-output')/name, name) for name in CASES]
        assert sum(row['phases'] for row in rows) == 987006426
        assert sum(row['physical_terminals'] for row in rows) == 57253628
        print('Every shard, signed phase and physical price is accounted for.', flush=True)
