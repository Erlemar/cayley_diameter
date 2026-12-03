"""Verify d_4(P) <= 37 for every odd 21-site permutation with a 5-run at shift +-9."""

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
COUNTS_TSV = HERE / 'twentyone_five_run_shift9_counts.tsv'
CERTS_TSV = HERE / 'twentyone_five_run_shift9_certificates.tsv'

COUNTS_DIGEST = 'e852535a84da51ef27381aa1ff3a8c41759220367750a9571ecadd9c7227f334'
CERTS_DIGEST = '9665526f3ce8cc29967c1d23cfcd0ea774e6c2c73b3aedad33ca624b7e5409a0'
EXPECTED_TOTALS = (4345625894400, 149427, 504139719, 5, 0)  # (sum_raw, sum_masks, sum_visits, sum_terminals, sum_open)

U_GENERIC = (0, 1, 2, 3, 4, 5, 6, 7, 15, 16, 17, 18, 19, 20)
CORNER_P20 = (0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17, 18, 19, 20)

# All 5 physical terminal permutations across the 120-cell search, with optimal 33-turn sorting words:
TERMINAL_CERTIFICATES = (
    (
        (2, 17, '-'),
        (9, 10, 11, 12, 13, 2, 15, 18, 17, 16, 1, 0, 20, 14, 5, 4, 3, 8, 7, 6, 19),
        (-5, -6, -8, -9, 7, 4, 3, -5, -21, 3, -21, 13, -6, -11, 3, 20, 2, -16, -8, -5, 13, -16, -11, 13, -8, 19, -5, -11, -8, -12, -9, 1, 18),
    ),
    (
        (2, 18, '-'),
        (9, 10, 11, 12, 13, 2, 16, 15, 20, 19, 18, 1, 0, 14, 4, 3, 8, 7, 6, 5, 17),
        (13, 11, 8, -4, -5, 7, -10, -12, -5, -14, -15, 13, 3, -21, 11, 19, -17, -18, 7, 6, 3, 2, -4, 10, 9, 7, 6, -20, -21, 3, 2, -4, -8),
    ),
    (
        (3, 16, '-'),
        (9, 10, 11, 12, 13, 3, 16, 15, 17, 0, 20, 19, 2, 14, 5, 1, 7, 4, 8, 6, 18),
        (12, 9, 8, -11, -14, -16, -4, 6, 13, 12, 5, 9, 8, -11, 5, 2, 1, 20, -17, 5, -2, 20, 19, -1, -16, -17, -3, -13, -4, -6, 9, 8, 10),
    ),
    (
        (15, 17, '-'),
        (9, 10, 11, 12, 13, 15, 17, 16, 18, 0, 20, 2, 1, 14, 3, 5, 4, 8, 7, 6, 19),
        (-3, 11, 8, -4, -21, -1, 7, -4, 20, -1, -9, -13, 17, -15, 12, -15, 20, -16, 19, 7, 6, -9, -3, 6, 5, -11, -8, -12, 4, 2, -9, 1, 18),
    ),
    (
        (16, 16, '-'),
        (9, 10, 11, 12, 13, 16, 6, 17, 19, 15, 18, 1, 0, 3, 2, 14, 5, 4, 8, 7, 20),
        (13, 11, -14, -3, -21, -16, -18, 10, -4, 15, 13, 7, -4, -19, -5, 3, -21, -18, -6, -9, 3, 11, 10, 8, 2, -5, -6, -7, -1, 4, 2, -9, -20),
    ),
)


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


def verify_terminal_words():
    """Verify all 5 physical terminal permutations and their explicit 33-turn sorting words."""
    assert len(TERMINAL_CERTIFICATES) == 5
    for (u, v, extra), perm, word in TERMINAL_CERTIFICATES:
        assert extra == '-'
        assert sorted(perm) == list(range(21))
        assert parity(perm) == 1
        assert list(perm[:5]) == [9, 10, 11, 12, 13]
        inv_p = [0] * 21
        for r, x in enumerate(perm):
            inv_p[x] = r
        got_uv = (perm[5], (13 - inv_p[8]) % 21)
        assert got_uv in {(u, v), (v, u)}, (got_uv, u, v)
        assert len(word) == 33 <= 37 and len(word) % 2 == 1
        cur = list(perm)
        for gen in word:
            assert 1 <= abs(gen) <= 21
            cur = apply_turn(cur, gen)
        assert cur == list(range(21))


def verify_reflection_inverse_symmetry():
    """Verify J P^{-1} J on {P odd : P(0..4) = 9..13}, reflection +-9 transfer, and 240-cell partition."""
    rng = random.Random(20261127)
    ext_sites = [x for x in range(21) if x not in range(9, 14)]
    for _ in range(200):
        cur = ext_sites[:]
        rng.shuffle(cur)
        p = [9, 10, 11, 12, 13] + cur
        if parity(p) == 0:
            p[5], p[6] = p[6], p[5]
        assert parity(p) == 1 and p[:5] == [9, 10, 11, 12, 13]

        inv_p = [0] * 21
        for r, x in enumerate(p):
            inv_p[x] = r

        u = p[5]
        v = (13 - inv_p[8]) % 21

        # Isometry Q = J P^{-1} J with J(i) = (13 - i) % 21:
        q = [(13 - inv_p[(13 - z) % 21]) % 21 for z in range(21)]
        inv_q = [0] * 21
        for r, x in enumerate(q):
            inv_q[x] = r
        assert parity(q) == 1 and q[:5] == [9, 10, 11, 12, 13]
        assert (q[5], (13 - inv_q[8]) % 21) == (v, u)

        # Reflection J_0(z) = (-z) % 21 transfers +9 to -9 (12 mod 21) while preserving odd sign:
        p_minus = [(-p[(-z) % 21]) % 21 for z in range(21)]
        assert parity(p_minus) == 1
        assert all((p_minus[(17 + j) % 21] - (17 + j)) % 21 == 12 for j in range(5))

    # Check wrapped-4 generator conjugation under both J(z) = (13 - z) % 21 and J_0(z) = (-z) % 21:
    for c in (13, 0):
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
    six_run_cells = [(p5, p20) for p5, p20 in direct_cells if p5 == 14 or p20 == 8]
    corner_cells = [(p5, p20) for p5, p20 in direct_cells if p5 == 8]
    assert len(six_run_cells) == 29 and len(corner_cells) == 15
    assert not (set(six_run_cells) & set(corner_cells))
    assert 29 + 15 + 14 + 2 * 91 == 240


def read_and_audit():
    verify_reflection_inverse_symmetry()
    verify_terminal_words()

    assert sha256(COUNTS_TSV.read_bytes()).hexdigest() == COUNTS_DIGEST
    cells = {}
    for row in COUNTS_TSV.read_text().splitlines()[1:]:
        d, u, v, c = map(int, row.split())
        assert d == 9 and c > 0 and (u, v) not in cells
        assert 0 <= u < 21 and 0 <= v < 21
        assert u not in range(9, 14) and v not in range(9, 14)
        cells[u, v] = c
    assert len(cells) == 226
    assert all(cells.get((v, u)) == c for (u, v), c in cells.items())
    assert sum(cells.values()) == 2924054235404
    assert sum(c for (u, v), c in cells.items() if u != 14 and v != 14) == 2456069768459
    for i, u in enumerate(U_GENERIC):
        for v in U_GENERIC[i:]:
            assert (u, v) in cells

    assert sha256(CERTS_TSV.read_bytes()).hexdigest() == CERTS_DIGEST
    certs = {}
    for row in CERTS_TSV.read_text().splitlines()[1:]:
        d_s, u_s, v_s, extra, method, *stats_s = row.split()
        d, u, v = int(d_s), int(u_s), int(v_s)
        stats = tuple(map(int, stats_s))
        assert d == 9 and method == 'prefixes' and len(stats) == 5
        raw, masks, visits, terminals, open_cnt = stats
        assert raw >= 0 and masks >= 0 and visits >= 0 and terminals >= 0 and open_cnt == 0
        key = (u, v, extra)
        assert key not in certs
        certs[key] = stats

    expected_keys = (
        {(u, v, '-') for i, u in enumerate(U_GENERIC) for v in U_GENERIC[i:]}
        | {(8, 8, f'20:{w}') for w in CORNER_P20}
    )
    assert set(certs) == expected_keys and len(certs) == 120
    totals = tuple(map(sum, zip(*certs.values())))
    assert totals == EXPECTED_TOTALS, f'Got {totals}, expected {EXPECTED_TOTALS}'
    term_keys = {k for k, v in certs.items() if v[3] > 0}
    assert term_keys == {k for k, _, _ in TERMINAL_CERTIFICATES}

    # Exhaustive cell-coverage verification over all (u, v) in {0..20}^2:
    for u in range(21):
        for v in range(21):
            if u in range(9, 14) or v in range(9, 14):
                assert (u, v) not in cells
                continue
            if u == 14 or v == 14:
                # Extends {0,1,2,3,4} to an odd 6-run at shift +9; covered at <= 37 by (798).
                continue
            if (u == 8) != (v == 8):
                # Impossible: u = 8 <=> P(5) = 8 <=> P^{-1}(8) = 5 <=> v = 8.
                assert (u, v) not in cells
                continue
            if u != 8:
                assert (min(u, v), max(u, v), '-') in certs
            else:
                for p20 in range(21):
                    if p20 in range(8, 14):
                        continue
                    assert (8, 8, f'20:{p20}') in certs

    print(
        'Audited 226 window cells, 120 exhaustive odd shift-9 certificates, and all 5 literal 33-turn terminal words:',
        f'visits={totals[2]}, terminals={totals[3]}, open={totals[4]}.',
        flush=True,
    )
    return cells, certs


def run_standalone_checks(graphs, work):
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    binary = work / 'verify_five_shift9_standalone'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            '-Wall',
            '-Wextra',
            '-DWRAPPED4_FIVE_SHIFT9_STANDALONE',
            str(HERE / 'verify_twentyone_five_run_shift9.cpp'),
            '-o',
            str(binary),
        ],
        check=True,
    )
    census_out = subprocess.check_output([str(binary), '--census'], text=True)
    assert 'Union over 21 starts and shifts +-9 even 411910769524424 odd 411910769524422' in census_out
    print(census_out.strip(), flush=True)

    if graphs is not None:
        win_out = subprocess.check_output([str(binary), '--windows', str(graphs.resolve())], text=True).splitlines()
        assert win_out[0] == 'Eight-label (4,4) joint control 26030 of 40320'
        assert win_out[1] == 'Central marks 12641552'
        observed = {}
        for line in win_out:
            if line.startswith('Cell '):
                d, u, v, c = map(int, line.split()[1:])
                assert d == 9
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

    program = work / 'verify_five_shift9_physical'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            *(f'-I{d}' for d in inc_dirs),
            str(HERE / 'verify_twentyone_five_run_shift9.cpp'),
            str(terminal_cpp),
            '-o',
            str(program),
        ],
        check=True,
    )

    items = list(certs.items())
    if sample:
        wanted = {(7, 7, '-'), (6, 7, '-'), (5, 7, '-'), (8, 8, '20:0')}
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

    rows = [line.split() for line in out if line.startswith('Cell 37 9 ')]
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
        f'Replayed {len(items)} physical shift-9 five-run placements with {workers} workers (open=0).',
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
