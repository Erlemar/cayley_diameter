"""Verify d_4(P) <= 38 for every even 21-site permutation with a 4-run at shift +-8."""

from argparse import ArgumentParser
from hashlib import sha256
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
COUNTS_TSV = HERE / 'twentyone_four_run_shift8_counts.tsv'
CERTS_TSV = HERE / 'twentyone_four_run_shift8_certificates.tsv'

COUNTS_DIGEST = '200933249c2fc89f8318ffe62f8946d9eb93ce38bd610909245f4e96bacece9f'
CERTS_DIGEST = '65b95d5bd879661ad5aa5cc8c59c5f3adbe858683bbda6696ce78df8591accb2'
EXPECTED_TOTALS = (12350780467200, 45289, 122470867, 0)  # (sum_raw, sum_masks, sum_visits, sum_terminals)

E_PRIME = (0, 1, 2, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20)
SUBCELLS_33 = (0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18, 19, 20)
ZERO_WINDOW_PAIRS = {(0, 2), (1, 2), (2, 2), (2, 18), (2, 19), (2, 20)}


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
    """Verify the reflection-inversion automorphism P_tilde on {P in A_21 : P(0..3) = 8..11}."""
    rng = random.Random(20261126)
    ext_sites = [x for x in range(21) if x not in (8, 9, 10, 11)]
    for _ in range(200):
        cur = ext_sites[:]
        rng.shuffle(cur)
        p = [8, 9, 10, 11] + cur
        if parity(p) == 1:
            p[4], p[5] = p[5], p[4]
        assert parity(p) == 0 and p[:4] == [8, 9, 10, 11]

        inv_p = [0] * 21
        for r, x in enumerate(p):
            inv_p[x] = r

        a = (p[4] - 4) % 21
        b = (7 - inv_p[7]) % 21

        # Automorphism + inversion: P_tilde(z) = (11 - P^{-1}((11 - z) % 21)) % 21 = sigma_11 P^{-1} sigma_11
        p_tilde = [(11 - inv_p[(11 - z) % 21]) % 21 for z in range(21)]
        inv_tilde = [0] * 21
        for r, x in enumerate(p_tilde):
            inv_tilde[x] = r
        assert parity(p_tilde) == 0 and p_tilde[:4] == [8, 9, 10, 11]
        assert ((p_tilde[4] - 4) % 21, (7 - inv_tilde[7]) % 21) == (b, a)

    # Check wrapped-4 generator conjugation under sigma_11(z) = (11 - z) % 21:
    # sigma_11 fixes identity, has even sign, and conjugates every wrapped 4-cycle to a wrapped 4-cycle.
    sig = [(11 - z) % 21 for z in range(21)]
    assert parity(sig) == 0
    assert [sig[sig[z]] for z in range(21)] == list(range(21))
    for gen in [g for s in range(1, 22) for g in (s, -s)]:
        base = list(range(21))
        moved = apply_turn(base, gen)
        conj = [sig[moved[sig[z]]] for z in range(21)]
        start = abs(gen) - 1
        ref_start = (11 - start - 3) % 21
        ref_gen = -(ref_start + 1) if gen > 0 else (ref_start + 1)
        assert conj == apply_turn(base, ref_gen)


def read_and_audit():
    verify_reflection_inverse_symmetry()

    assert sha256(COUNTS_TSV.read_bytes()).hexdigest() == COUNTS_DIGEST
    cells = {}
    for row in COUNTS_TSV.read_text().splitlines()[1:]:
        d, a, b, c = map(int, row.split())
        assert d == 8 and c > 0 and (a, b) not in cells
        assert 0 <= a < 21 and 0 <= b < 21
        assert (4 + a) % 21 not in range(8, 12) and (7 - b) % 21 not in range(0, 4)
        cells[a, b] = c
    assert len(cells) == 246
    assert all(cells.get((b, a)) == c for (a, b), c in cells.items())
    assert sum(cells.values()) == 2548459186494
    assert sum(c for (a, b), c in cells.items() if a != 8 and b != 8) == 2006841084192
    missing_nonext = {
        (a, b)
        for i, a in enumerate(E_PRIME)
        for b in E_PRIME[i:]
        if (a, b) not in cells
    }
    assert missing_nonext == ZERO_WINDOW_PAIRS

    assert sha256(CERTS_TSV.read_bytes()).hexdigest() == CERTS_DIGEST
    certs = {}
    for row in CERTS_TSV.read_text().splitlines()[1:]:
        d_s, a_s, b_s, extra, method, *stats_s = row.split()
        d, a, b = int(d_s), int(a_s), int(b_s)
        stats = tuple(map(int, stats_s))
        assert d == 8 and method == 'prefixes' and len(stats) == 4
        raw, masks, visits, terminals = stats
        assert raw >= 0 and masks >= 0 and visits >= 0 and terminals == 0
        key = (a, b, extra)
        assert key not in certs
        certs[key] = stats

    expected_keys = (
        {(a, b, '-') for i, a in enumerate(E_PRIME) for b in E_PRIME[i:]}
        | {(3, 3, f'20:{x}') for x in SUBCELLS_33}
    )
    assert set(certs) == expected_keys and len(certs) == 136
    totals = tuple(map(sum, zip(*certs.values())))
    assert totals == EXPECTED_TOTALS, f'Got {totals}, expected {EXPECTED_TOTALS}'

    # Exhaustive cell-coverage verification over all (a, b) in {0..20}^2:
    for a in range(21):
        for b in range(21):
            if a in (4, 5, 6, 7) or b in (4, 5, 6, 7):
                assert (a, b) not in cells
                continue
            if a == 8 or b == 8:
                # Extends {0,1,2,3} to an even 5-run; covered by (671) and (788).
                continue
            if (a == 3) != (b == 3):
                # Impossible: P(4) = 7 <=> P^{-1}(7) = 4.
                assert (a, b) not in cells
                continue
            if a != 3:
                assert (min(a, b), max(a, b), '-') in certs
            else:
                # Cell (3, 3) has P(4) = 7. Partition directly over all 16 distinct sites P(20) not in {7..11}:
                for p20 in range(21):
                    if p20 in (7, 8, 9, 10, 11):
                        continue
                    assert (3, 3, f'20:{p20}') in certs

    print(
        'Audited 246 window cells and 136 exhaustive certificates:',
        f'visits={totals[2]}, terminals={totals[3]}, remaining=0.',
        flush=True,
    )
    return cells, certs


def run_standalone_checks(graphs, work):
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    binary = work / 'verify_shift8_standalone'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            '-Wall',
            '-Wextra',
            '-DWRAPPED4_SHIFT8_STANDALONE',
            str(HERE / 'verify_twentyone_four_run_shift8.cpp'),
            '-o',
            str(binary),
        ],
        check=True,
    )
    census_out = subprocess.check_output([str(binary), '--census'], text=True)
    assert 'Union over 21 starts and shifts +-8 even 7028877670908788 odd 7028877670908828' in census_out
    print(census_out.strip(), flush=True)

    if graphs is not None:
        win_out = subprocess.check_output([str(binary), '--windows', str(graphs.resolve())], text=True).splitlines()
        assert win_out[0] == 'Nine-label (4,5) joint control 229760 of 362880'
        observed = {}
        for line in win_out:
            if line.startswith('Cell '):
                d, a, b, c = map(int, line.split()[1:])
                assert d == 8
                observed[a, b] = c
        return observed
    return None


def build_and_replay_physical(graphs, tables, work, certs, workers, sample):
    tables = tables.resolve()
    graphs = graphs.resolve()
    cxx = shlex.split(os.environ.get('CXX', 'c++'))

    # Support either an already-prepared search directory (containing signed-hall-nine.cpp)
    # or building from the repository zip archives via verify_twentyone_agreeing_run.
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
        env = prepare_physical(tables, {38}, False, work)
        link_marked_prices(tables, work)
        run_cwd = work
        inc_dirs = [str(work), str(ROOT)]
        terminal_cpp = work / 'signed-hall-terminal.cpp'

    program = work / 'verify_shift8_physical'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            *(f'-I{d}' for d in inc_dirs),
            str(HERE / 'verify_twentyone_four_run_shift8.cpp'),
            str(terminal_cpp),
            '-o',
            str(program),
        ],
        check=True,
    )

    items = list(certs.items())
    if sample:
        # Replay the (3, 3) Klein-4 core, a zero-window cell, a small positive cell, and a medium cell.
        wanted = {(0, 2, '-'), (0, 0, '-'), (0, 9, '-'), (3, 3, '20:12')}
        items = [(k, v) for k, v in items if k in wanted]
    else:
        items.sort(key=lambda kv: (-kv[1][2], kv[0]))

    stdin_lines = []
    for (a, b, extra), _ in items:
        if extra == '-':
            stdin_lines.append(f'{a} {b}\n')
        else:
            r_s, x_s = extra.split(':')
            stdin_lines.append(f'{a} {b} {r_s} {x_s}\n')

    out = subprocess.check_output(
        [str(program), '--search', str(graphs / 'priority-projected38'), str(workers)],
        cwd=run_cwd,
        env=env,
        input=''.join(stdin_lines),
        text=True,
    ).splitlines()

    rows = [line.split() for line in out if line.startswith('Cell 38 8 ')]
    assert len(rows) == len(items)
    for parts, ((a, b, extra), expected_stats) in zip(rows, items):
        raw_idx = parts.index('raw')
        tag_tokens = parts[3:raw_idx]
        want_tokens = [str(a), str(b)] + ([] if extra == '-' else [extra])
        got_stats = tuple(map(int, (parts[raw_idx + 1], parts[raw_idx + 3], parts[raw_idx + 5], parts[raw_idx + 7])))
        assert tag_tokens == want_tokens and got_stats == expected_stats, (parts, a, b, extra, expected_stats)

    print(f'Replayed {len(items)} physical shift-8 four-run placements with {workers} workers (0 terminals).', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled (do not pass -O).')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs', type=Path, metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables', type=Path, metavar='PHYSICAL_TABLE_DIRECTORY')
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--sample', action='store_true', help='replay 4 representative physical placements')
    args = parser.parse_args()
    if args.workers < 1 or (args.tables and not args.graphs) or (args.sample and not args.tables):
        parser.error('Use positive --workers, --graphs with --tables, and --tables with --sample.')

    cells, certs = read_and_audit()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        observed_cells = run_standalone_checks(args.graphs, work)
        if observed_cells is not None:
            assert observed_cells == cells
            print('Native C++ replay matched all 246 nonzero 12-window survivor counts.', flush=True)
        if args.tables is not None:
            build_and_replay_physical(args.graphs, args.tables, work, certs, args.workers, args.sample)
