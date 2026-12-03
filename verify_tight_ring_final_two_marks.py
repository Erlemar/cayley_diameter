"""Audit prefix-split all-size gap inductions returned for the final two-mark classes."""
from argparse import ArgumentParser
from itertools import product
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_two_marks_six_wide import records
from verify_tight_ring_two_marks_sparse import BANK, HERE, NEUTRAL, component, count, growth_control, patterns, read_chart_file

# Cyclic lists, base gap vectors, representatives including required enlargements, SHA-256.
RESULTS = {
    (5, 4): (300, 13996800, 16253866, 'a0e3b8faa243a3ae1aae86e91508cfa562f665b7ff74ed8c51dbc72a25be365f'),
    (5, 5): (135, 37791360, 51661740, '1d1fb5105d5af1746af46237f9301b42e04d0ad4b4b71b25d2b65614292d9ef3'),
    (5, 6): (35, 58786560, 105110147, 'cd86d59fb279ec7b73eec37ba4af92c47b5b33dff0f65438378b83f781a2a184'),
}


def jobs_for(cases, t):
    jobs = []
    for row in cases:
        for fixed in product(range(6), repeat=t-4):
            line = ' '.join(map(str, (len(jobs), *row)))
            if fixed:
                line += ' | ' + ' '.join(map(str, fixed))
            jobs.append(line + '\n')
    return jobs


def audit(d, t, atoms, rerun, controls, bank):
    expected_lists, expected_roots, expected_visits, fingerprint = RESULTS[d, t]
    cls = f'{d}-{t}'
    files = records(HERE / f'CLAUDE_two_mark_{cls}.tar.xz', fingerprint)
    assert len(files) == 4 * 512
    cases = patterns(d, t, atoms)
    assert len(cases) == expected_lists
    jobs = jobs_for(cases, t)
    roots = visits = completed = 0
    for shard in range(512):
        def read(name):
            return files[f's{cls}/{name}-{cls}-{shard}.txt']
        owned = range(shard, len(jobs), 512)
        inputs = ''.join(jobs[i] for i in owned)
        assert read('shard') == inputs and read('status').strip() == '0' and read('stderr') == ''
        receipts = read('receipt').splitlines()
        assert len(receipts) == len(owned)
        for i, row in zip(owned, receipts):
            tag, *fields = row.split()
            index, base, visited, small, unpriced, additional = map(int, fields)
            assert tag == 'Family' and index == i and base == 6**6 and small == unpriced == 0
            assert additional >= 0 and visited == base + additional
            roots += base
            visits += visited
            completed += 1
        if rerun is not None and shard == rerun[0]:
            _, exe, prices, path = rerun
            path.write_text(inputs)
            result = subprocess.check_output([exe, prices, path, str(atoms.index(NEUTRAL)), '0'], text=True)
            assert result.splitlines() == receipts
            print('Native shard', shard, 'matched', len(owned), 'jobs for', cls, flush=True)
    assert (completed, roots, visits) == (len(jobs), expected_roots, expected_visits)
    assert roots == len(cases) * 6**(t + 2)
    print('Difference', d, 'wider ordinary intervals', t, 'cyclic lists', len(cases),
          'shards 512 jobs', len(jobs), 'roots', roots, 'visits', visits, 'open 0', flush=True)
    print('Labeled boards at m=47 in one orientation', count(d, t, 47, cases), flush=True)
    if controls:
        turns = sum(growth_control(atoms, cases[i], bank) for i in (0, len(cases)//2, len(cases)-1))
        print('Six physical gap-growth controls, turns', turns, flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--replay-shard', type=int, choices=range(512), metavar='0..511')
    parser.add_argument('--growth-controls', action='store_true')
    args = parser.parse_args()
    atoms = sorted({component(k, j) for k in range(1, 10) for j in range(k+1)})
    bank, turns, guards = read_chart_file(HERE / 'tight_ring_two_mark_sparse_charts.txt.gz', atoms, BANK)
    assert (len(bank), turns, guards) == (18771, 492228, 14)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        rerun = None
        if args.replay_shard is not None:
            exe, prices = work / 'gaps', work / 'prices'
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                            HERE / 'verify_tight_ring_two_surplus_gaps.cpp', '-o', exe], check=True)
            with prices.open('w') as out:
                for seq, (q, k, cost, *_) in bank.items():
                    print(q, k, cost, *seq, file=out)
            rerun = args.replay_shard, exe, prices, work / 'selected'
        for d, t in RESULTS:
            audit(d, t, atoms, rerun, args.growth_controls, bank)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
