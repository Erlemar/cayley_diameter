"""Verify Claude's full all-length receipts at difference six and four or five wider intervals."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import os
import shlex
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from verify_tight_ring_two_marks_sparse import BANK, HERE, NEUTRAL, component, count, growth_control, patterns, read_chart_file


RESULTS = {4: (830, 38724480, 44043666), 5: (495, 138568320, 180800776)}
FINGERPRINT = '8c9fd847e2145abe0ecb88bf4637de9c610b7146a75a2028976ee17cb6392add'


def records(path, fingerprint=FINGERPRINT):
    assert sha256(path.read_bytes()).hexdigest() == fingerprint
    files = {}
    with tarfile.open(path, 'r|xz') as archive:
        for item in archive:
            if item.isfile():
                assert item.name not in files
                files[item.name] = archive.extractfile(item).read().decode()
    return files


def main(args):
    atoms = sorted({component(k, a) for k in range(1, 10) for a in range(k+1)})
    bank, turns, guards = read_chart_file(HERE/'tight_ring_two_mark_sparse_charts.txt.gz', atoms, BANK)
    assert (len(bank), turns, guards) == (18771, 492228, 14)
    files = records(HERE/'CLAUDE_difference_six_wide_4_5.tar.xz')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe, prices = work/'gaps', work/'prices'
        if args.replay_shard is not None:
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                            HERE/'verify_tight_ring_two_surplus_gaps.cpp', '-o', exe], check=True)
            with prices.open('w') as out:
                for seq, (q, k, cost, *_) in bank.items():
                    print(q, k, cost, *seq, file=out)
        for t in (4, 5):
            cases = patterns(6, t, atoms)
            base = visits = grown = 0
            for shard in range(256):
                def read(name):
                    return files[f's{t}/{name}-{t}-{shard}.txt']
                assert read('stderr') == '' and read('status').strip() == '0'
                keys = list(range(shard, len(cases), 256))
                expected_jobs = ''.join(' '.join(map(str, (i, *cases[i])))+'\n' for i in keys)
                assert read('shard') == expected_jobs
                lines = read('receipt').splitlines()
                assert len(lines) == len(keys)
                for i, line in zip(keys, lines):
                    tag, *fields = line.split()
                    key, initial, reps, small, opened, more = map(int, fields)
                    assert tag == 'Family' and key == i and small == opened == 0 and more >= 0
                    assert initial == 6**(t+2) and reps == initial+more
                    base += initial
                    visits += reps
                    grown += more
                if shard == args.replay_shard:
                    jobs = work/'one-shard'
                    jobs.write_text(expected_jobs)
                    output = subprocess.check_output([exe, prices, jobs, str(atoms.index(NEUTRAL)), '0'], text=True)
                    assert output.splitlines() == lines
            assert (len(cases), base, visits) == RESULTS[t]
            print('Difference 6, wider intervals', t, 'lists', len(cases), 'base', base, 'visits', visits,
                  'additional representatives', grown, 'open 0', flush=True)
            print('Labeled boards at m=47, one orientation', count(6, t, 47, cases), flush=True)
            if args.growth_controls:
                spent = sum(growth_control(atoms, cases[i], bank) for i in (0, len(cases)//2, len(cases)-1))
                print('Physically replayed six base and enlarged controls, turns', spent, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--replay-shard', type=int, help='Repeat this native shard at both widths.')
    parser.add_argument('--growth-controls', action='store_true')
    options = parser.parse_args()
    if options.replay_shard is not None and not 0 <= options.replay_shard < 256:
        parser.error('The shard index must lie in 0 through 255.')
    main(options)
