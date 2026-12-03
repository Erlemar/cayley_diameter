"""Verify d_4(P) <= 37 for every odd 21-site permutation with a 5-run at shift +-8."""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial
import os
from pathlib import Path
import random
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent if (HERE.parent / 'verify_twentyone_agreeing_run.cpp').exists() else Path(
    '/Users/andreylukyanenko/projects_new/cycles_diameter'
)
COUNTS_TSV = HERE / 'twentyone_five_run_shift8_counts.tsv'
CERTS_TSV = HERE / 'twentyone_five_run_shift8_certificates.tsv'

COUNTS_DIGEST = '414eb765de3400201a7cb044df41ff0bdb099e45450f964b9b8798192945aad7'
CERTS_DIGEST = '32a5a28a12da7fc31cbb5f4c96c823646b323bd99b859a59650bc9a61a6d37c3'
EXPECTED_TOTALS = (2814148915200, 84206, 64210282, 0, 0)  # (sum_raw, sum_masks, sum_visits, sum_terminals, sum_open)

U_GENERIC = (0, 1, 2, 3, 4, 5, 6, 14, 15, 16, 17, 18, 19, 20)
CORNER_P20 = (0, 1, 2, 3, 4, 5, 6, 13, 14, 15, 16, 17, 18, 19, 20)


def parity(p):
    inv = 0
    for i, x in enumerate(p):
        for y in p[i + 1:]:
            inv ^= x > y
    return inv


def apply_turn(p, gen):
    n = len(p)
    start = abs(gen) - 1
    shift = 1 if gen > 0 else 3
    q = list(p)
    for k in range(4):
        q[(start + k) % n] = p[(start + (k + shift) % 4) % n]
    return q


def verify_reflection_inverse_symmetry():
    """Verify J P^{-1} J on {P odd : P(0..4) = 8..12}, reflection +-8 transfer, and 240-cell partition."""
    rng = random.Random(20261127)
    ext_sites = [x for x in range(21) if x not in range(8, 13)]
    for _ in range(200):
        cur = ext_sites[:]
        rng.shuffle(cur)
        p = [8, 9, 10, 11, 12] + cur
        if parity(p) == 0:
            p[5], p[6] = p[6], p[5]
        assert parity(p) == 1 and p[:5] == [8, 9, 10, 11, 12]

        inv_p = [0] * 21
        for r, x in enumerate(p):
            inv_p[x] = r

        u = p[5]
        v = (12 - inv_p[7]) % 21

        # Isometry Q = J P^{-1} J with J(i) = (12 - i) % 21:
        q = [(12 - inv_p[(12 - z) % 21]) % 21 for z in range(21)]
        inv_q = [0] * 21
        for r, x in enumerate(q):
            inv_q[x] = r
        assert parity(q) == 1 and q[:5] == [8, 9, 10, 11, 12]
        assert (q[5], (12 - inv_q[7]) % 21) == (v, u)

        # Reflection J_0(z) = (-z) % 21 transfers +8 to -8 (13 mod 21) while preserving odd sign:
        p_minus = [(-p[(-z) % 21]) % 21 for z in range(21)]
        assert parity(p_minus) == 1
        assert all((p_minus[(17 + j) % 21] - (17 + j)) % 21 == 13 for j in range(5))

    # Check wrapped-4 generator conjugation under both J(z) = (12 - z) % 21 and J_0(z) = (-z) % 21:
    for c in (12, 0):
        sig = [(c - z) % 21 for z in range(21)]
        assert parity(sig) == 0
        assert [sig[sig[z]] for z in range(21)] == list(range(21))
        for gen in [g for s in range(1, 22) for g in (s, -s)]:
            base = list(range(21))
            moved = apply_turn(base, gen)
            conj = [sig[moved[sig[z]]] for z in range(21)]
            start = abs(gen) - 1
            ref_start = (c - start - 3) % 21
            ref_gen = -(ref_start + 1) if gen > 0 else (ref_start + 1)
            assert conj == apply_turn(base, ref_gen)

    # Verify exact 240-cell partition accounting:
    direct_cells = [(p5, p20) for p5 in ext_sites for p20 in ext_sites if p5 != p20]
    assert len(direct_cells) == 240
    assert len(direct_cells) * (factorial(14) // 2) == factorial(16) // 2 == 10461394944000
    six_run_cells = [(p5, p20) for p5, p20 in direct_cells if p5 == 13 or p20 == 7]
    corner_cells = [(p5, p20) for p5, p20 in direct_cells if p5 == 7]
    assert len(six_run_cells) == 29 and len(corner_cells) == 15
    assert not (set(six_run_cells) & set(corner_cells))
    assert 29 + 15 + 14 + 2 * 91 == 240


def read_and_audit():
    verify_reflection_inverse_symmetry()

    assert sha256(COUNTS_TSV.read_bytes()).hexdigest() == COUNTS_DIGEST
    cells = {}
    for row in COUNTS_TSV.read_text().splitlines()[1:]:
        d, u, v, c = map(int, row.split())
        assert d == 8 and c > 0 and (u, v) not in cells
        assert 0 <= u < 21 and 0 <= v < 21
        assert u not in range(8, 13) and v not in range(8, 13)
        cells[u, v] = c
    assert len(cells) == 226
    assert all(cells.get((v, u)) == c for (u, v), c in cells.items())
    assert sum(cells.values()) == 1809199280440
    assert sum(c for (u, v), c in cells.items() if u != 13 and v != 13) == 1504946993530
    for i, u in enumerate(U_GENERIC):
        for v in U_GENERIC[i:]:
            assert (u, v) in cells

    assert sha256(CERTS_TSV.read_bytes()).hexdigest() == CERTS_DIGEST
    certs = {}
    for row in CERTS_TSV.read_text().splitlines()[1:]:
        d_s, u_s, v_s, extra, method, *stats_s = row.split()
        d, u, v = int(d_s), int(u_s), int(v_s)
        stats = tuple(map(int, stats_s))
        assert d == 8 and method == 'prefixes' and len(stats) == 5
        raw, masks, visits, terminals, open_cnt = stats
        assert raw >= 0 and masks >= 0 and visits >= 0 and terminals == 0 and open_cnt == 0
        key = (u, v, extra)
        assert key not in certs
        certs[key] = stats

    expected_keys = (
        {(u, v, '-') for i, u in enumerate(U_GENERIC) for v in U_GENERIC[i:]}
        | {(7, 7, f'20:{w}') for w in CORNER_P20}
    )
    assert set(certs) == expected_keys and len(certs) == 120
    totals = tuple(map(sum, zip(*certs.values())))
    assert totals == EXPECTED_TOTALS, f'Got {totals}, expected {EXPECTED_TOTALS}'

    # Exhaustive cell-coverage verification over all (u, v) in {0..20}^2:
    for u in range(21):
        for v in range(21):
            if u in range(8, 13) or v in range(8, 13):
                assert (u, v) not in cells
                continue
            if u == 13 or v == 13:
                # Extends {0,1,2,3,4} to an odd 6-run at shift +8; covered at <= 37 by (671).
                continue
            if (u == 7) != (v == 7):
                # Impossible: u = 7 <=> P(5) = 7 <=> P^{-1}(7) = 5 <=> v = 7.
                assert (u, v) not in cells
                continue
            if u != 7:
                assert (min(u, v), max(u, v), '-') in certs
            else:
                for p20 in range(21):
                    if p20 in range(7, 13):
                        continue
                    assert (7, 7, f'20:{p20}') in certs

    print(
        'Audited 226 window cells and 120 exhaustive odd shift-8 certificates:',
        f'visits={totals[2]}, terminals={totals[3]}, open={totals[4]}.',
        flush=True,
    )
    return cells, certs


def run_standalone_checks(graphs, work):
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    binary = work / 'verify_five_shift8_standalone'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            '-Wall',
            '-Wextra',
            '-DWRAPPED4_FIVE_SHIFT8_STANDALONE',
            str(HERE / 'verify_twentyone_five_run_shift8.cpp'),
            '-o',
            str(binary),
        ],
        check=True,
    )
    census_out = subprocess.check_output([str(binary), '--census'], text=True)
    assert 'Union over 21 starts and shifts +-8 even 411911462936822 odd 411911462936820' in census_out
    print(census_out.strip(), flush=True)

    if graphs is not None:
        win_out = subprocess.check_output([str(binary), '--windows', str(graphs.resolve())], text=True).splitlines()
        assert win_out[0] == 'Eight-label (4,4) joint control 26030 of 40320'
        observed = {}
        for line in win_out:
            if line.startswith('Cell '):
                d, u, v, c = map(int, line.split()[1:])
                assert d == 8
                observed[u, v] = c
        return observed
    return None


def build_and_replay_physical(graphs, tables, work, certs, workers, sample):
    tables = tables.resolve()
    graphs = graphs.resolve()
    cxx = shlex.split(os.environ.get('CXX', 'c++'))

    if (tables / 'signed-hall-nine.cpp').is_file() and (tables / 'signed-hall-terminal.cpp').is_file():
        run_cwd = tables
        env = dict(os.environ, WRAPPED4_TABLES=str(tables))
        extra_inc = os.environ.get('AGY_INCLUDE_DIR')
        inc_dirs = ([extra_inc] if extra_inc else []) + [str(tables), str(ROOT)]
        terminal_cpp = tables / 'signed-hall-terminal.cpp'
    else:
        if str(ROOT) not in sys.path:
            sys.path.insert(0, str(ROOT))
        from verify_twentyone_odd_frontier import extract_hall, link_marked_prices
        from verify_twentyone_travel_ranges import prepare_physical

        extract_hall(work)
        env = prepare_physical(tables, {37}, False, work)
        link_marked_prices(tables, work)
        run_cwd = work
        inc_dirs = [str(work), str(ROOT)]
        terminal_cpp = work / 'signed-hall-terminal.cpp'

    program = work / 'verify_five_shift8_physical'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            *(f'-I{d}' for d in inc_dirs),
            str(HERE / 'verify_twentyone_five_run_shift8.cpp'),
            str(terminal_cpp),
            '-o',
            str(program),
        ],
        check=True,
    )

    items = list(certs.items())
    if sample:
        wanted = {(6, 6, '-'), (5, 6, '-'), (0, 0, '-'), (7, 7, '20:4')}
        items = [(k, v) for k, v in items if k in wanted]
    else:
        items.sort(key=lambda kv: (-kv[1][2], kv[0]))

    stdin_lines = []
    for (u, v, extra), _ in items:
        if extra == '-':
            stdin_lines.append(f'{u} {v}\n')
        else:
            r_s, x_s = extra.split(':')
            stdin_lines.append(f'{u} {v} {r_s} {x_s}\n')

    out = subprocess.check_output(
        [str(program), '--search', str(graphs / 'priority-projected37'), str(workers)],
        cwd=run_cwd,
        env=env,
        input=''.join(stdin_lines),
        text=True,
    ).splitlines()

    rows = [line.split() for line in out if line.startswith('Cell 37 8 ')]
    assert len(rows) == len(items)
    for parts, ((u, v, extra), expected_stats) in zip(rows, items):
        raw_idx = parts.index('raw')
        tag_tokens = parts[3:raw_idx]
        want_tokens = [str(u), str(v)] + ([] if extra == '-' else [extra])
        got_stats = tuple(
            map(
                int,
                (
                    parts[raw_idx + 1],
                    parts[raw_idx + 3],
                    parts[raw_idx + 5],
                    parts[raw_idx + 7],
                    parts[raw_idx + 9],
                ),
            )
        )
        assert tag_tokens == want_tokens and got_stats == expected_stats, (parts, u, v, extra, expected_stats)

    print(
        f'Replayed {len(items)} physical shift-8 five-run placements with {workers} workers (0 terminals, 0 open).',
        flush=True,
    )


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled (do not pass -O).')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs', type=Path, metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables', type=Path, metavar='PHYSICAL_TABLE_DIRECTORY')
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--sample', action='store_true', help='replay representative physical placements')
    args = parser.parse_args()
    if args.workers < 1 or (args.tables and not args.graphs) or (args.sample and not args.tables):
        parser.error('Use positive --workers, --graphs with --tables, and --tables with --sample.')

    cells, certs = read_and_audit()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        observed_cells = run_standalone_checks(args.graphs, work)
        if observed_cells is not None:
            assert observed_cells == cells
            print('Native C++ replay matched all 226 nonzero 12-window odd survivor counts.', flush=True)
        if args.tables is not None:
            build_and_replay_physical(args.graphs, args.tables, work, certs, args.workers, args.sample)
