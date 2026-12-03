"""Verify d_4(P) <= 37 (and max = 37) for every odd 21-site permutation with a 6-run at shift +-10."""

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
COUNTS_TSV = HERE / 'twentyone_six_run_shift10_counts.tsv'
CERTS_TSV = HERE / 'twentyone_six_run_shift10_certificates.tsv'

COUNTS_DIGEST = '9cfefacd45ca9bc2feb306b3d8526e36d5d9449f23887550961fb60a43d60075'
CERTS_DIGEST = 'c53a4117f443f5447d96c10c067f93da841350009d7b8a8ed5212043a294a1bb'
EXPECTED_TOTALS = (213241593600, 55078, 152450402, 2056, 0)  # (sum_raw, sum_masks, sum_visits, sum_terminals, sum_open)

# Already certified in (798) / twentyone_six_boundary_certificates.tsv (SHA-256 a2d35314faa391d7...):
PRIOR_798_CERTS_DIGEST = 'a2d35314faa391d7100a16f7477357a9f333da971f6efc3d04655ddd902c1c96'
SETTLED_798_SINGLES = {0, 1, 3, 20}
SETTLED_798_PAIRS = {(2, 16), (16, 17), (16, 18), (16, 19), (17, 18)}
A_DOM = (0, 1, 2, 3, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20)
R10_COORDS = (2, 11, 12, 13, 14, 15, 16, 17, 18, 19)

# Sharp odd witness P_* (swap adjacent exterior ranks 6 and 7 of R_10): d_2(P_*) = 109 => d_4(P_*) >= 37,
# together with an explicit 37-turn sorting word certifying d_4(P_*) = 37:
SHARP_37_WITNESS = (10, 11, 12, 13, 14, 15, 17, 16, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
SHARP_37_WORD = (
    1, 4, 21, -18, -19, 3, -20, -21, -1, -2, -6, -3, -12, -13, -14, -15, -16, -17,
    11, 14, 10, 13, 9, 8, 7, 12, -18, -15, -4, -5, -6, -19, 21, 21, -16, -18, -19,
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


def d2_circular(p):
    """Exact cyclic adjacent-transposition distance on C_21 via zero-winding affine lifts."""
    n = len(p)
    raw = [(p[i] - i) % n for i in range(n)]
    q, rem = divmod(sum(raw), n)
    assert rem == 0
    ord_idx = sorted(range(n), key=lambda i: raw[i], reverse=True)
    w = [i + raw[i] for i in range(n)]
    for k in range(q):
        w[ord_idx[k]] -= n
    assert sum(w[i] - i for i in range(n)) == 0
    inv = 0
    for i in range(n):
        for j in range(i + 1, i + n):
            r, per = j % n, j // n
            tj = w[r] + n * per
            if w[i] > tj:
                inv += (w[i] - tj + n - 1) // n
    return inv


def verify_sharp_37_witness():
    """Verify d_2(P_*) = 109 => d_4(P_*) >= 37 and replay the explicit 37-turn sorting word."""
    assert sorted(SHARP_37_WITNESS) == list(range(21))
    assert parity(SHARP_37_WITNESS) == 1
    assert SHARP_37_WITNESS[:6] == (10, 11, 12, 13, 14, 15)
    assert d2_circular(SHARP_37_WITNESS) == 109
    assert len(SHARP_37_WORD) == 37

    cur = list(SHARP_37_WITNESS)
    for gen in SHARP_37_WORD:
        assert 1 <= abs(gen) <= 21
        nxt = apply_turn(cur, gen)
        assert abs(d2_circular(nxt) - d2_circular(cur)) <= 3
        cur = nxt
    assert cur == list(range(21)) and d2_circular(cur) == 0


def verify_reflection_inverse_symmetry():
    """Verify J P^{-1} J on {P odd : P(0..5) = 10..15}, +-10 reflection, and 210-cell partition."""
    rng = random.Random(20261128)
    ext_sites = [x for x in range(21) if x not in range(10, 16)]
    for _ in range(200):
        cur = ext_sites[:]
        rng.shuffle(cur)
        p = [10, 11, 12, 13, 14, 15] + cur
        if parity(p) == 0:
            p[6], p[7] = p[7], p[6]
        assert parity(p) == 1 and p[:6] == [10, 11, 12, 13, 14, 15]

        inv_p = [0] * 21
        for r, x in enumerate(p):
            inv_p[x] = r

        a = (p[6] - 6) % 21
        b = (9 - inv_p[9]) % 21

        # Isometry Q = J P^{-1} J with J(i) = (15 - i) % 21:
        q = [(15 - inv_p[(15 - z) % 21]) % 21 for z in range(21)]
        inv_q = [0] * 21
        for r, x in enumerate(q):
            inv_q[x] = r
        assert parity(q) == 1 and q[:6] == [10, 11, 12, 13, 14, 15]
        assert ((q[6] - 6) % 21, (9 - inv_q[9]) % 21) == (b, a)

        # Reflection J_0(z) = (-z) % 21 transfers +10 to -10 (11 mod 21) while preserving odd sign:
        p_minus = [(-p[(-z) % 21]) % 21 for z in range(21)]
        assert parity(p_minus) == 1
        assert all((p_minus[(16 + j) % 21] - (16 + j)) % 21 == 11 for j in range(6))

    # Check wrapped-4 generator conjugation under both J(z) = (15 - z) % 21 and J_0(z) = (-z) % 21:
    for c in (15, 0):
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

    # Verify exact 210-cell partition accounting:
    direct_cells = [(p6, p20) for p6 in ext_sites for p20 in ext_sites if p6 != p20]
    assert len(direct_cells) == 210
    assert len(direct_cells) * (factorial(13) // 2) == factorial(15) // 2 == 653837184000
    seven_run_cells = [(p6, p20) for p6, p20 in direct_cells if p6 == 16 or p20 == 9]
    corner_cells = [(p6, p20) for p6, p20 in direct_cells if p6 == 9]
    assert len(seven_run_cells) == 27 and len(corner_cells) == 14
    assert not (set(seven_run_cells) & set(corner_cells))
    assert 27 + 14 + 69 + 1 + 10 + 89 == 210


def read_and_audit():
    verify_reflection_inverse_symmetry()
    verify_sharp_37_witness()

    assert sha256(COUNTS_TSV.read_bytes()).hexdigest() == COUNTS_DIGEST
    cells = {}
    for row in COUNTS_TSV.read_text().splitlines()[1:]:
        d, a, b, c = map(int, row.split())
        assert d == 10 and c > 0 and (a, b) not in cells
        assert a in A_DOM and b in A_DOM
        cells[a, b] = c
    assert len(cells) == 197
    assert all(cells.get((b, a)) == c for (a, b), c in cells.items())
    assert sum(cells.values()) == 381000366380
    assert sum(c for (a, b), c in cells.items() if a != 10 and b != 10) == 322217824846

    prior_certs = ROOT / 'twentyone_six_boundary_certificates.tsv'
    if prior_certs.is_file():
        assert sha256(prior_certs.read_bytes()).hexdigest() == PRIOR_798_CERTS_DIGEST
        singles_seen, pairs_seen = set(), set()
        for row in prior_certs.read_text().splitlines()[1:]:
            d_s, a_s, b_s, *_ = row.split()
            if int(d_s) != 10:
                continue
            a_i, b_i = int(a_s), int(b_s)
            if b_i == -1:
                singles_seen.add(a_i)
            else:
                pairs_seen.add((min(a_i, b_i), max(a_i, b_i)))
        assert singles_seen == SETTLED_798_SINGLES and pairs_seen == SETTLED_798_PAIRS

    prior_counts = ROOT / 'twentyone_six_boundary_counts.tsv'
    if prior_counts.is_file():
        ref_d10 = {}
        for row in prior_counts.read_text().splitlines()[1:]:
            w_s, d_s, a_s, b_s, c_s = row.split()
            if int(w_s) == 6 and int(d_s) == 10:
                ref_d10[int(a_s), int(b_s)] = int(c_s)
        assert ref_d10 == cells

    assert sha256(CERTS_TSV.read_bytes()).hexdigest() == CERTS_DIGEST
    certs = {}
    for row in CERTS_TSV.read_text().splitlines()[1:]:
        d_s, a_s, b_s, method, *stats_s = row.split()
        d, a, b = int(d_s), int(a_s), int(b_s)
        stats = tuple(map(int, stats_s))
        assert d == 10 and method == 'prefixes' and len(stats) == 5
        assert a <= b and a in R10_COORDS and b in R10_COORDS
        raw, masks, visits, terminals, open_cnt = stats
        assert raw > 0 and masks > 0 and visits > 0 and terminals >= 0 and open_cnt == 0
        assert (a, b) not in certs
        certs[a, b] = stats

    expected_keys = {
        (a, b)
        for i, a in enumerate(R10_COORDS)
        for b in R10_COORDS[i:]
        if (a, b) != (2, 2) and (a, b) not in SETTLED_798_PAIRS
    }
    assert set(certs) == expected_keys and len(certs) == 49
    totals = tuple(map(sum, zip(*certs.values())))
    assert totals == EXPECTED_TOTALS, f'Got {totals}, expected {EXPECTED_TOTALS}'

    # Exhaustive cell-coverage & window-survivor reconciliation over all (a, b) in {0..20}^2:
    rem_window_sum = 0
    rem_ordered_cells = 0
    for a in range(21):
        for b in range(21):
            if a not in A_DOM or b not in A_DOM or ((a == 3) != (b == 3)):
                assert (a, b) not in cells
                continue
            assert (a, b) in cells
            if a == 10 or b == 10:
                # Extends {0..5} to an odd 7-run at shift +10; covered at <= 37 by (671).
                continue
            if a in SETTLED_798_SINGLES or b in SETTLED_798_SINGLES:
                # Covered at <= 37 in (798) / twentyone_six_boundary_certificates.tsv.
                continue
            if (a, b) == (2, 2):
                # Maps {0..7} onto {8..15}: 8-site common interval covered at <= 37 by (542).
                assert cells[a, b] == 818440661
                continue
            pair = (min(a, b), max(a, b))
            if pair in SETTLED_798_PAIRS:
                # Covered at <= 37 in (798) / twentyone_six_boundary_certificates.tsv.
                continue
            assert pair in certs
            rem_window_sum += cells[a, b]
            rem_ordered_cells += 1

    assert rem_ordered_cells == 89 and rem_window_sum == 184161317638

    print(
        'Audited 197 window cells, 49 exhaustive odd shift-10 six-run certificates (89 ordered cells),',
        'and the sharp 37-turn odd witness:',
        f'visits={totals[2]}, terminals={totals[3]}, open={totals[4]}.',
        flush=True,
    )
    return cells, certs


def run_standalone_checks(graphs, work):
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    binary = work / 'verify_six_shift10_standalone'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            '-Wall',
            '-Wextra',
            '-DWRAPPED4_SIX_SHIFT10_STANDALONE',
            str(HERE / 'verify_twentyone_six_run_shift10.cpp'),
            '-o',
            str(binary),
        ],
        check=True,
    )
    census_out = subprocess.check_output([str(binary), '--census'], text=True)
    assert 'Normalized P(0..5)=10..15 odd 653837184000 seven-run 84064780800 non-extending 569772403200' in census_out
    assert 'Union over 21 starts and shifts +-10 even 25630365592680 odd 25630365592650' in census_out
    print(census_out.strip(), flush=True)

    if graphs is not None:
        win_out = subprocess.check_output([str(binary), '--windows', str(graphs.resolve())], text=True).splitlines()
        assert win_out[0] == 'Eight-label (4,4) joint control 26030 of 40320'
        assert win_out[1] == 'Unequal halves (3,5) joint control 25986 of 40320'
        assert win_out[2] == 'Central marks 9217987'
        observed = {}
        for line in win_out:
            if line.startswith('Cell '):
                d, a, b, c = map(int, line.split()[1:])
                assert d == 10
                observed[a, b] = c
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

    program = work / 'verify_six_shift10_physical'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            *(f'-I{d}' for d in inc_dirs),
            str(HERE / 'verify_twentyone_six_run_shift10.cpp'),
            str(terminal_cpp),
            '-o',
            str(program),
        ],
        check=True,
    )

    items = list(certs.items())
    if sample:
        wanted = {(15, 15), (15, 18), (14, 17), (2, 17)}
        items = [(k, v) for k, v in items if k in wanted]
    else:
        items.sort(key=lambda kv: (-kv[1][2], kv[0]))

    stdin_lines = [f'{a} {b}\n' for (a, b), _ in items]

    out = subprocess.check_output(
        [str(program), '--search', str(graphs / 'priority-projected37'), str(workers)],
        cwd=run_cwd,
        env=env,
        input=''.join(stdin_lines),
        text=True,
    ).splitlines()

    rows = [line.split() for line in out if line.startswith('Cell 37 10 ')]
    assert len(rows) == len(items)
    for parts, ((a, b), expected_stats) in zip(rows, items):
        raw_idx = parts.index('raw')
        tag_tokens = parts[3:raw_idx]
        want_tokens = [str(a), str(b)]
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
        assert tag_tokens == want_tokens and got_stats == expected_stats, (parts, a, b, expected_stats)

    print(
        f'Replayed {len(items)} physical shift-10 six-run placements with {workers} workers (open=0).',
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
            print('Native C++ replay matched all 197 nonzero 12-window odd survivor counts.', flush=True)
        if args.tables is not None:
            build_and_replay_physical(args.graphs, args.tables, work, certs, args.workers, args.sample)
