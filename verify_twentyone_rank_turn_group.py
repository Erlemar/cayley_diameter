"""Bound the entire even 21-site group by counting admissible half-walks at every origin mask."""
from argparse import ArgumentParser
from gzip import decompress
from hashlib import sha256
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_rank_turn_counts import BOUNDARY_ROWS, HERE, build, check_ledger
from verify_twentyone_tight_rings import DATA, digest
from verify_twentyone_window_travel import reflect


LEDGER = HERE / 'twentyone_even_rank_neighbor_origins.tsv.gz'
UNCOMPRESSED_SHA = '68f44eef0810bc6cabb20f8083efdcc6f57fd74161c6919334a1aa85f803057c'
ODD_BOUND = 509519618099509307


def mirror(mask):
    return reflect(21, 10, mask)


def read_counts():
    payload = decompress(LEDGER.read_bytes())
    assert sha256(payload).hexdigest() == UNCOMPRESSED_SHA
    lines = payload.decode('ascii').splitlines()
    assert lines[0] == 'mask\teven\todd'
    counts = {}
    for line in lines[1:]:
        mask, even, odd = map(int, line.split())
        assert mask.bit_count() == 10 and mask <= mirror(mask) and mask not in counts
        assert 0 <= min(even, odd) <= max(even, odd) <= factorial(10)*factorial(11)//2
        counts[mask] = even, odd
    assert len(counts) == 33421 and sum(m == mirror(m) for m in counts) == 42
    earlier = check_ledger()
    deep = {m: row[-1] for (cap, depth), rows in earlier.items() if cap == 38
            for m, row in rows.items()}
    assert len(deep) == 128 and all(min(m,mirror(m)) in counts for m in deep)
    subtotal = best = extra_origins = 0
    for mask, (even, _) in counts.items():
        weight = 1 + (mask != mirror(mask))
        subtotal += weight * even
        refined = min(even, deep.get(mask, even))
        best += weight * refined
        if refined < even:
            extra_origins += weight
    assert (subtotal, best, extra_origins) == (23859303510159274, 23841954010177432, 128)
    coverage = factorial(21) - ODD_BOUND - best
    assert coverage == 50557580599599753261
    print('Even upper from 66800 origin masks', subtotal, 'after deeper counts', best,
          'whole-group lower coverage', coverage, flush=True)
    return counts


def replay(counts, graphs, jobs, sample, work):
    for name, expected in DATA.items():
        assert digest(graphs/name) == expected, name
    upper = graphs/'priority-projected38'
    live = {int(parts[0]) for line in upper.read_text().splitlines()
            if int((parts := line.split())[2])}
    assert len(live) == 66800 and all(mirror(m) in live for m in live)
    assert {m for m in live if m <= mirror(m)} == counts.keys()
    lower = graphs/'priority-projected37'
    windows = build(work, 'verify_twentyone_rank_turn_windows')
    trace = build(work, 'verify_twentyone_consecutive_trace')
    relation = work/'neighbor-marks.bin'
    nlow, nrows, before, after = BOUNDARY_ROWS[38]
    output = subprocess.check_output([windows, '--filter', lower, upper.with_suffix('.bin'),
                                      relation], text=True).strip()
    assert output == (f'Lower masks {nlow} boundary conditions 9 records {nrows} '
                      f'nonempty {nrows} {nrows} tuples {before} {after}')
    origins = sorted(counts)
    if sample:
        first = next(m for m in origins if m != mirror(m))
        origins = [first, mirror(first), next(m for m in origins if m == mirror(m))]
    for j in range(0, len(origins), 4096):
        subset = origins[j:j+4096]
        roots = work/'origins.txt'
        roots.write_text(''.join(f'{m}\n' for m in subset))
        command = [trace, '21', upper, graphs/'priority-edges38', '--origin-masks', roots,
                   str(jobs), '135', '179', relation, '6', '--inverse-marks',
                   '--rank-neighbor-masks', lower]
        output = subprocess.check_output(command, text=True).splitlines()
        assert output[0].startswith('Distinct consecutive omissions ')
        observed = [tuple(map(int, line.split())) for line in output[1:]]
        assert len(observed) == len(subset) and {m for m, _, _ in observed} == set(subset)
        for m, even, odd in observed:
            assert (even, odd) == counts[min(m, mirror(m))]
        print('Replayed depth-six origin masks', j + len(subset), 'of', len(origins), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs', type=Path)
    parser.add_argument('--sample', action='store_true')
    parser.add_argument('--workers', type=int, default=3)
    args = parser.parse_args()
    if args.workers < 1 or (args.sample and not args.graphs):
        parser.error('Use a positive worker count and supply the graph directory for a sample replay.')
    counts = read_counts()
    if args.graphs:
        with TemporaryDirectory() as tmp:
            replay(counts, args.graphs, args.workers, args.sample, Path(tmp))
