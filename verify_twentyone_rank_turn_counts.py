"""Reproduce signed 21-site counts after testing windows of rank-turn neighbors."""
from argparse import ArgumentParser
from hashlib import sha256
from math import factorial
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_inverse_omissions import FINAL, literal_control, physical_counts, read_ledger
from verify_twentyone_tight_rings import DATA, digest
from verify_twentyone_window_travel import reflect


HERE = Path(__file__).resolve().parent
LOWER_SHA = '4069c802e252e69a55b49e3161883eb19d9c1fa674ee5c8675b663f3cd8f8eff'
BOUNDARY_ROWS = {
    37: (260978, 154204, 684627288, 683797590),
    38: (154204, 66800, 184759869, 184264793),
}


def check_ledger():
    path = HERE / 'twentyone_rank_neighbor_counts.tsv'
    assert sha256(path.read_bytes()).hexdigest() == 'fef6cc53fa3b4e745537de2b2e9bf038515a097f96184aeb3a1d49b94c410778'
    earlier = read_ledger()
    old_physical, previous_bounds = physical_counts(earlier)
    groups = {key: {} for key in earlier}
    bounds = [FINAL.copy() for _ in range(3)]
    for line in path.read_text().splitlines()[1:]:
        cap, depth, mask, inverse, physical, updated, neighbor = map(int, line.split())
        key = cap, depth
        assert earlier[key][mask][1] == inverse
        assert 0 <= neighbor <= updated <= physical <= inverse and mask not in groups[key]
        if mask in old_physical.get(key, {}):
            assert old_physical[key][mask] == (inverse, physical)
        groups[key][mask] = (physical, updated, neighbor)
        for bound, count in zip(bounds, groups[key][mask]):
            bound[cap] -= inverse - count
    for key, rows in groups.items():
        assert rows.keys() == earlier[key].keys()
        assert all(rows[reflect(21, 10, mask)] == counts for mask, counts in rows.items())
    assert all(bounds[2][cap] <= bounds[1][cap] <= bounds[0][cap] <= previous_bounds[cap] for cap in FINAL)
    assert bounds[2] == {37: 509519618099509307, 38: 26207040677693136}
    for name, bound in zip(('Earlier physical tests', 'Updated straight runs', 'Rank-turn windows'), bounds):
        print(name, 'odd upper count', bound[37], 'even upper count', bound[38],
              'guaranteed coverage', factorial(21) - sum(bound.values()), flush=True)
    return groups


def build(work, stem):
    program = work / stem
    subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17', '-pthread',
                    HERE / (stem + '.cpp'), '-o', program], check=True)
    return program


def replay(groups, graphs, lower36, work, trace, windows, workers, one_pair):
    for name, expected in DATA.items():
        assert digest(graphs / name) == expected, name
    assert digest(lower36) == LOWER_SHA
    for cap in (37, 38):
        graph = graphs / f'priority-projected{cap}'
        relation = graphs / f'priority-projected{cap}.bin'
        lower = lower36 if cap == 37 else graphs / 'priority-projected37'
        nlow, nrows, before, after = BOUNDARY_ROWS[cap]
        summary = subprocess.check_output([windows, '--filter', lower, relation,
                                           work / 'neighbor-marks.bin'], text=True).strip()
        assert summary == (f'Lower masks {nlow} boundary conditions 9 records {nrows} nonempty '
                           f'{nrows} {nrows} tuples {before} {after}')
        print('Signed budget', cap, 'eliminated boundary tuples', before - after, flush=True)
        for depth in ((7,) if one_pair else range(7, 11)):
            rows = groups[cap, depth]
            masks = sorted(m for m in rows if m < reflect(21, 10, m))
            if one_pair:
                masks = [masks[0], reflect(21, 10, masks[0])]
            roots = work / 'roots.txt'
            roots.write_text(''.join(f'{m}\n' for m in masks))
            lo, hi = (124, 183) if cap == 37 else (135, 179)
            cmd = [trace, '21', graph, graphs / f'priority-edges{cap}', '--origin-masks', roots,
                   str(workers), str(lo), str(hi), relation, str(depth), '--inverse-marks',
                   '--inverse-endpoints']
            modes = [('--physical-patterns', str(cap)), ('--updated-patterns', str(cap)),
                     ('--updated-patterns', str(cap), '--rank-neighbor-masks', lower)]
            for col, flags in enumerate(modes):
                output = subprocess.check_output(cmd + list(flags), text=True).splitlines()
                assert output[0] == f'Exact circular travel {lo} {hi}'
                values = [tuple(map(int, line.split())) for line in output[1:]]
                assert len(values) == len(masks)
                assert {m: (o if cap % 2 else e) for m, e, o in values} == {m: rows[m][col] for m in masks}
            print('Replayed budget', cap, 'depth', depth, 'origins', len(masks), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs', type=Path)
    parser.add_argument('--lower36', type=Path)
    parser.add_argument('--one-pair', action='store_true')
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    if bool(args.graphs) != bool(args.lower36) or (args.one_pair and not args.graphs) or args.workers < 1:
        parser.error('Supply both signed graph paths for physical replay, and a positive worker count.')
    groups = check_ledger()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        windows = build(work, 'verify_twentyone_rank_turn_windows')
        trace = build(work, 'verify_twentyone_exact_travel_trace')
        ungraded = build(work, 'verify_twentyone_consecutive_trace')
        subsequence = subprocess.check_output([windows, '--controls'], text=True).strip()
        assert subsequence == 'Literal seven-site prefix checks 90720; nine-site boundary records 30240'
        print(subsequence, flush=True)
        literal_control(work, trace, patterns=True, neighbors=True, ungraded=ungraded)
        if args.graphs:
            replay(groups, args.graphs.resolve(), args.lower36.resolve(), work, trace, windows,
                   args.workers, args.one_pair)
