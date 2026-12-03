"""Partition a single straight triple at +10 on 21 sites into physical cap-38 searches."""
from argparse import ArgumentParser
from itertools import permutations
import json
from pathlib import Path
import os
import subprocess

def cells():
    # H(P)(r)=12-P^{-1}(12-r) fixes P(0,1,2)=(10,11,12).
    # It exchanges u=P(3) and v=12-P^{-1}(9).
    generic = sorted(set(range(21)) - {9, 10, 11, 12, 13})
    trials = []
    groups = set()
    def arguments(r, x, s, y):
        return 10, r, (x-r) % 21, s, (y-s) % 21
    for i, u in enumerate(generic):
        for v in generic[i:]:
            other = (12 - v) % 21
            assert other not in (0, 1, 2, 3, 20)
            trials.append(arguments(3, u, other, 9))
            groups.update(((u, v), (v, u)))
    assert len(trials) == 136 and len(groups) == 256
    for y in sorted(set(range(21)) - {9, 10, 11, 12}):
        trials.append(arguments(3, 9, 20, y))
    assert len(trials) == len(set(trials)) == 153
    free = set(range(21)) - {10, 11, 12}
    direct = list(permutations(free, 2))
    assert sum(x == 13 or y == 9 for x, y in direct) == 33
    assert sum(x == 9 for x, y in direct) == 17
    assert sum(x not in (9, 13) and y != 9 for x, y in direct) == 256
    return trials


def prepare(work, tables, graphs):
    from verify_twentyone_agreeing_run import build_physical_search
    from verify_twentyone_twelve_packets import GRAPH_DIGESTS, file_hash

    for cap, signatures in GRAPH_DIGESTS.items():
        graph = graphs / f'priority-projected{cap}'
        assert (file_hash(graph), file_hash(graph.with_suffix('.bin'))) == signatures
    work.mkdir(parents=True, exist_ok=True)
    if (work/'unique-ten-config.json').exists():
        raise SystemExit('Choose a fresh build directory or use its existing --run entry point.')
    exe, env = build_physical_search(tables, work, 'verify_twentyone_two_runs.cpp')
    config = dict(exe=str(exe), graph=str(graphs / 'priority-projected38'), tables=env['WRAPPED4_TABLES'])
    (work/'unique-ten-config.json').write_text(json.dumps(config) + '\n')


def verify_output(lines, cell):
    terminals = set()
    opened = set()
    summary = None
    for line in lines:
        p = line.split()
        if not p or p[0] not in ('TERM', 'OPEN', 'Three'):
            continue
        if p[0] == 'Three':
            assert summary is None and tuple(map(int, p[1:7])) == (38, *cell)
            assert p[7::2] == ['raw', 'masks', 'visits', 'terminals', 'open']
            summary = tuple(map(int, p[8::2]))
            continue
        board = tuple(map(int, p[1:]))
        assert len(board) == 21 and set(board) == set(range(21))
        assert sum(x > y for i, x in enumerate(board) for y in board[i+1:]) % 2 == 0
        d, r, e, s, f = cell
        assert all(board[i] == i + d for i in range(3))
        assert board[r] == (r+e) % 21 and board[s] == (s+f) % 21
        result = terminals if p[0] == 'TERM' else opened
        assert board not in result
        result.add(board)
    assert summary is not None and min(summary) >= 0
    assert opened <= terminals and summary[-2:] == (len(terminals), len(opened))
    return summary


def main():
    parser = ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--list', action='store_true')
    action.add_argument('--prepare', type=Path, metavar='BUILD')
    action.add_argument('--run', type=int, choices=range(153), metavar='0..152')
    action.add_argument('--audit', type=Path, metavar='RECEIPTS')
    parser.add_argument('--graphs', type=Path)
    parser.add_argument('--tables', type=Path)
    parser.add_argument('--work', type=Path)
    args = parser.parse_args()
    jobs = cells()
    if args.list:
        for i, cell in enumerate(jobs):
            print(i, *cell)
    elif args.prepare:
        if not args.graphs or not args.tables:
            parser.error('--prepare requires --graphs and --tables')
        prepare(args.prepare.resolve(), args.tables.resolve(), args.graphs.resolve())
    elif args.audit:
        total = [0] * 5
        for i, cell in enumerate(jobs):
            assert (args.audit / f'search-{i}.status').read_text().strip() == '0'
            row = verify_output((args.audit / f'search-{i}.out').read_text().splitlines(), cell)
            total = [a+b for a,b in zip(total, row)]
        print('Completed all 153 physical searches. Raw assignments, masks, visits, terminals, open', *total)
    else:
        if not args.work:
            parser.error('--run requires --work pointing to the prepared build')
        work = args.work.resolve()
        c = json.loads((work / 'unique-ten-config.json').read_text())
        key = jobs[args.run]
        env = dict(os.environ, WRAPPED4_TABLES=c['tables'])
        proc = subprocess.run([c['exe'], '38', c['graph'], '3', '1', '1', '--unique-triple-domains'],
                              cwd=work, env=env, input=' '.join(map(str, key))+'\n',
                              text=True, stdout=subprocess.PIPE)
        print(proc.stdout, end='', flush=True)
        proc.check_returncode()
        verify_output(proc.stdout.splitlines(), key)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
