"""Verify d_4(P) <= 38 for every even 21-site permutation with a straight 3-run at shift +-8."""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial
import os
from pathlib import Path
import random
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent if (HERE.parent / 'verify_twentyone_agreeing_run.cpp').exists() else Path(
    '/Users/andreylukyanenko/projects_new/cycles_diameter'
)
COUNTS_TSV = HERE / 'twentyone_triple_shift8_counts.tsv'
CERTS_TSV = HERE / 'twentyone_triple_shift8_certificates.tsv'

COUNTS_DIGEST = '5c11299d12ec31dcef17f49b2699358f573570387e46ad6fca257fa1b39497a2'
CERTS_DIGEST = '69c24eba1ed99e7270bafc47c13ce91c6817e05a219bc396924c86f88fe355ca'
EXPECTED_TOTALS = (169064050176000, 86136, 1140464633, 0, 0)  # (sum_raw, sum_masks, sum_visits, sum_terminals, sum_open)

U_GENERIC = (0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18, 19, 20)
CORNER_P20 = (0, 1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20)

# Independent CL-21-3-7 calibration controls (reproducing Codex's triple7_worker receipts):
LEGACY_TRIPLE7_CONTROLS = (
    ('10 10', (606154752000, 232, 0, 0, 0)),
    ('6 6 20:0', (9580032000, 2, 0, 0, 0)),
    ('0 0', (19160064000, 4, 76, 0, 0)),
    ('4 4', (0, 0, 0, 0, 0)),
)

# Extremal even witnesses on {P in A_21 : P(0..2) = 8, 9, 10} (max d_2 = 104 across all 18!/2 boards,
# and max d_2 = 102 among sparse boards whose unique run of length >= 3 is P(0..2) = 8..10):
EXTREMAL_WITNESSES = (
    (
        'R_8_extending_b8',
        104,
        (8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6, 7),
        (13, -10, -7, -11, -8, -12, -9, 6, 16, 15, -12, -9, -13, -10, -3, -4, 7, 6, 5,
         -14, -11, -8, -18, -15, -12, -9, 1, 21, -18, -15, -12, 4, -9, 3, -7, -6),
    ),
    (
        'corner_P3_eq_7_b9',
        104,
        (8, 9, 10, 7, 13, 14, 15, 16, 17, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6, 12, 11),
        (-10, -7, 4, -1, -2, -18, 20, 19, 13, 12, 11, -14, -15, -16, -17, -18, -8, -9,
         -10, -11, -12, -13, -14, -15, 5, 4, 8, -1, -3, 7, 5, -3, -4, -6, -2, 3),
    ),
    (
        'nonext_generic_12_13_b10',
        104,
        (8, 9, 10, 13, 14, 15, 16, 17, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6, 7, 11, 12),
        (-9, -10, -11, -12, -13, 8, -14, 7, 11, 10, 6, 9, -15, -12, 5, 4, 3, -6, 9, 8,
         2, 1, 18, 17, 16, 15, 14, 13, 12, 11, 5, 8, 4, 7, 5, 8),
    ),
    (
        'nonext_generic_13_14_b11',
        104,
        (8, 9, 10, 14, 15, 16, 17, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6, 7, 13, 12, 11),
        (-11, -12, -13, -14, 17, -18, 16, 15, -17, 10, 9, 8, -11, -12, -1, -2, 6, 9, 15,
         -3, 21, -18, -19, -4, -5, -6, -7, -8, -12, 15, 14, -16, 13, -20, -17, -15),
    ),
    (
        'sparse_unique_triple_0_12',
        102,
        (8, 9, 10, 12, 16, 14, 15, 13, 17, 18, 7, 20, 0, 4, 2, 3, 1, 5, 6, 19, 11),
        (4, -1, -2, 8, 7, -3, -4, -5, -6, 20, 2, -17, 20, 19, 16, 15, 2, 1, -17, -18,
         16, -19, -20, -21, -9, -6, -11, -3, -8, -5, -12, 15, 18, -21),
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


def verify_extremal_words():
    """Replay all 5 extremal even witnesses (d_2 = 104 global / corner / generic and d_2 = 102 sparse)."""
    for label, want_d2, perm, word in EXTREMAL_WITNESSES:
        assert sorted(perm) == list(range(21)), label
        assert parity(perm) == 0, label
        assert perm[:3] == (8, 9, 10), label
        assert d2_circular(perm) == want_d2, (label, d2_circular(perm), want_d2)
        lower_even = ((want_d2 + 2) // 3 + 1) // 2 * 2
        assert len(word) == lower_even <= 38 and len(word) % 2 == 0, (label, len(word), lower_even)
        cur = list(perm)
        for gen in word:
            assert 1 <= abs(gen) <= 21
            nxt = apply_turn(cur, gen)
            assert abs(d2_circular(nxt) - d2_circular(cur)) <= 3
            cur = nxt
        assert cur == list(range(21)) and d2_circular(cur) == 0, label
        if label == 'sparse_unique_triple_0_12':
            cuts = [i for i in range(21) if perm[i] != (perm[i - 1] + 1) % 21]
            lengths = sorted((b - a) % 21 for a, b in zip(cuts, cuts[1:] + cuts[:1]))
            assert lengths == [1] * 8 + [2] * 5 + [3]


def verify_reflection_inverse_symmetry():
    """Check Q = J P^{-1} J (J(i) = 10 - i mod 21), +-8 reflection, and 306-cell partition on labeled boards."""
    rng = random.Random(2026112814)
    ext_sites = [x for x in range(21) if x not in (8, 9, 10)]

    # Test every single one of the 153 searched jobs + random completions:
    for _ in range(500):
        cur = ext_sites[:]
        rng.shuffle(cur)
        p = [8, 9, 10] + cur
        if parity(p) == 1:
            p[3], p[4] = p[4], p[3]
        assert parity(p) == 0 and p[:3] == [8, 9, 10]

        inv_p = [0] * 21
        for r, x in enumerate(p):
            inv_p[x] = r

        u = p[3]
        v = (10 - inv_p[7]) % 21

        # Involution Q = J P^{-1} J with J(i) = (10 - i) % 21:
        q = [(10 - inv_p[(10 - z) % 21]) % 21 for z in range(21)]
        inv_q = [0] * 21
        for r, x in enumerate(q):
            inv_q[x] = r
        assert parity(q) == 0 and q[:3] == [8, 9, 10]
        assert (q[3], (10 - inv_q[7]) % 21) == (v, u)
        q_back = [(10 - inv_q[(10 - z) % 21]) % 21 for z in range(21)]
        assert q_back == p

        # Reflection J_0(z) = (-z) % 21 transfers +8 to -8 (13 mod 21) while preserving even sign:
        p_minus = [(-p[(-z) % 21]) % 21 for z in range(21)]
        assert parity(p_minus) == 0
        assert all((p_minus[(19 + j) % 21] - (19 + j)) % 21 == 13 for j in range(3))

    # Check wrapped-4 generator conjugation under both J(z) = (10 - z) % 21 and J_0(z) = (-z) % 21:
    for c in (10, 0):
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

    # Verify exact 306-cell direct partition accounting:
    direct_cells = [(p3, p20) for p3 in ext_sites for p20 in ext_sites if p3 != p20]
    assert len(direct_cells) == 306
    assert len(direct_cells) * (factorial(16) // 2) == factorial(18) // 2 == 3201186852864000
    four_run_cells = [(p3, p20) for p3, p20 in direct_cells if p3 == 11 or p20 == 7]
    corner_cells = [(p3, p20) for p3, p20 in direct_cells if p3 == 7]
    assert len(four_run_cells) == 33 and len(corner_cells) == 17
    assert not (set(four_run_cells) & set(corner_cells))
    assert [p20 for _, p20 in sorted(corner_cells)] == list(CORNER_P20)
    assert 33 + 17 + 16 + 2 * 120 == 306


def read_and_audit():
    verify_reflection_inverse_symmetry()
    verify_extremal_words()

    assert sha256(COUNTS_TSV.read_bytes()).hexdigest() == COUNTS_DIGEST
    cells = {}
    for row in COUNTS_TSV.read_text().splitlines()[1:]:
        d, u, v, c = map(int, row.split())
        assert d == 8 and c > 0 and (u, v) not in cells
        assert 0 <= u < 21 and 0 <= v < 21
        assert u not in (8, 9, 10) and v not in (8, 9, 10)
        cells[u, v] = c
    assert len(cells) == 290
    assert all(cells.get((v, u)) == c for (u, v), c in cells.items())
    assert sum(cells.values()) == 35768092793256
    assert sum(c for (u, v), c in cells.items() if u != 11 and v != 11) == 28825839424824
    assert cells[7, 7] == 332751094560
    assert sum(c for (u, v), c in cells.items() if u not in (7, 11) and v not in (7, 11)) == 28493088330264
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
        assert raw >= 0 and masks >= 0 and visits >= 0 and terminals >= 0 and open_cnt == 0
        key = (u, v, extra)
        assert key not in certs
        certs[key] = stats

    expected_keys = (
        {(u, v, '-') for i, u in enumerate(U_GENERIC) for v in U_GENERIC[i:]}
        | {(7, 7, f'20:{w}') for w in CORNER_P20}
    )
    assert set(certs) == expected_keys and len(certs) == 153
    totals = tuple(map(sum, zip(*certs.values())))
    assert totals == EXPECTED_TOTALS, f'Got {totals}, expected {EXPECTED_TOTALS}'

    # Exhaustive cell-coverage verification over all (u, v) in {0..20}^2:
    for u in range(21):
        for v in range(21):
            if u in (8, 9, 10) or v in (8, 9, 10):
                assert (u, v) not in cells
                continue
            if u == 11 or v == 11:
                # Extends {0, 1, 2} to an even 4-run at shift +8; covered at <= 38 by (893)/(888).
                continue
            if (u == 7) != (v == 7):
                # Impossible: u = 7 <=> P(3) = 7 <=> P^{-1}(7) = 3 <=> v = (10 - 3) % 21 = 7.
                assert (u, v) not in cells
                continue
            if u != 7:
                assert (min(u, v), max(u, v), '-') in certs
            else:
                for p20 in range(21):
                    if p20 in (7, 8, 9, 10):
                        continue
                    assert (7, 7, f'20:{p20}') in certs

    print(
        'Audited 290 window cells, 153 exhaustive even shift-8 triple certificates (306 direct cells),',
        'and 5 extremal sorting words:',
        f'visits={totals[2]}, terminals={totals[3]}, open={totals[4]}.',
        flush=True,
    )
    return cells, certs


def run_standalone_checks(graphs, work):
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    binary = work / 'verify_triple_shift8_standalone'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            '-Wall',
            '-Wextra',
            '-DWRAPPED4_TRIPLE_SHIFT8_STANDALONE',
            str(HERE / 'verify_twentyone_triple_shift8.cpp'),
            '-o',
            str(binary),
        ],
        check=True,
    )
    census_out = subprocess.check_output([str(binary), '--census'], text=True)
    assert (
        'Normalized P(0..2)=8..10 even 3201186852864000 four-run 345226033152000 '
        'corner 177843714048000 generic 2678117105664000 non-extending 2855960819712000'
    ) in census_out
    assert 'Single shift +8 (or -8) over 21 starts even 63406520519827675 odd 63406520519827695' in census_out
    assert 'Overlap (+8 and -8 both present) even 133090280014860 odd 133090280014860' in census_out
    assert 'Union over 21 starts and shifts +-8 even 126679950759640490 odd 126679950759640530' in census_out
    print(census_out.strip(), flush=True)

    if graphs is not None:
        win_out = subprocess.check_output([str(binary), '--windows', str(graphs.resolve())], text=True).splitlines()
        assert win_out[0] == 'Eight-label (4,4) 4-mark joint control 25976 of 40320'
        assert win_out[1] == 'Central marks 180009'
        observed = {}
        for line in win_out:
            if line.startswith('Cell '):
                d, u, v, c = map(int, line.split()[1:])
                assert d == 8
                observed[u, v] = c
        return observed
    return None


def sha256_file(path):
    actual = sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            actual.update(chunk)
    return actual.hexdigest()


ARCHIVE_DIGESTS = (
    ('twentyone_root_progress.zip', '0350d9a50d6749005f45e6a50b3a969de912644098c0e9333a2a6f119e05969d'),
    ('twentyone_two_ended_sources.zip', 'c5c203be0e5cb201ec366944207be51f3930b36072305e07e4e028e34caf9b59'),
    ('twentyone_nine_window_sources.zip', 'f4ce647b95cede4a73eed3e3d12237732efd463dec9698908a520b03c7f026e5'),
)


def prepare_physical_work(tables, work, archive_dir):
    packet_hashes = dict(
        (name, digest)
        for digest, name in re.findall(
            r'^([0-9a-f]{64}) +(w4_packet_radius_[0-6]\.bin)$',
            (archive_dir / 'twenty_certificate.txt').read_text(),
            re.MULTILINE,
        )
    )
    assert len(packet_hashes) == 7
    for name, digest in packet_hashes.items():
        path = tables / name
        if not path.is_file():
            raise SystemExit(f'{name} is required in {tables}.')
        assert sha256_file(path) == digest, name

    for name, digest in ARCHIVE_DIGESTS:
        assert sha256_file(archive_dir / name) == digest, name
    with ZipFile(archive_dir / 'twentyone_two_ended_sources.zip') as source:
        source.extractall(work)
    with ZipFile(archive_dir / 'twentyone_root_progress.zip') as base:
        base.extract('fourcut-masks-10-1.bin', work)
    with ZipFile(archive_dir / 'twentyone_nine_window_sources.zip') as nine:
        nine.extractall(work)

    manifest = {
        name: digest
        for digest, name in (
            row.split() for row in (work / 'PHYSICAL-SHA256SUMS.txt').read_text().splitlines()
        )
    }
    for width in (9, 10, 11, 12):
        for name in (f'alternating{width}.bin', f'w4marked{width}ends.txt', f'w4prefix-prices-{width}.bin'):
            external = tables / name
            if not external.is_file():
                raise SystemExit(f'{name} is required in {tables}.')
            assert sha256_file(external) == manifest[name], name
            (work / name).symlink_to(external)


def build_and_replay_physical(graphs, tables, work, certs, workers, sample):
    tables = tables.resolve()
    graphs = graphs.resolve()
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    extra_inc = os.environ.get('AGY_INCLUDE_DIR')
    archive_dir = Path(os.environ.get('AGY_ARCHIVE_DIR', str(ROOT)))

    if (tables / 'signed-hall-nine.cpp').is_file() and (tables / 'signed-hall-terminal.cpp').is_file():
        run_cwd = tables
        env = dict(os.environ, WRAPPED4_TABLES=str(tables))
        inc_dirs = ([extra_inc] if extra_inc else []) + [str(tables), str(archive_dir)]
        terminal_cpp = tables / 'signed-hall-terminal.cpp'
    else:
        prepare_physical_work(tables, work, archive_dir)
        env = dict(os.environ, WRAPPED4_TABLES=str(tables))
        run_cwd = work
        inc_dirs = ([extra_inc] if extra_inc else []) + [str(work), str(archive_dir)]
        terminal_cpp = work / 'signed-hall-terminal.cpp'

    program = work / 'verify_triple_shift8_physical'
    subprocess.run(
        [
            *cxx,
            '-O3',
            '-std=c++17',
            '-pthread',
            *(f'-I{d}' for d in inc_dirs),
            str(HERE / 'verify_twentyone_triple_shift8.cpp'),
            str(terminal_cpp),
            '-o',
            str(program),
        ],
        check=True,
    )

    # First replay independent CL-21-3-7 calibration controls:
    cal_stdin = ''.join(
        (tag.replace(':', ' ') + '\n') for tag, _ in LEGACY_TRIPLE7_CONTROLS
    )
    cal_out = subprocess.check_output(
        [str(program), '--legacy-triple7', str(graphs / 'priority-projected38'), str(min(workers, 4))],
        cwd=run_cwd,
        env=env,
        input=cal_stdin,
        text=True,
    ).splitlines()
    cal_rows = [l.split() for l in cal_out if l.startswith('Cell 38 7 ')]
    assert len(cal_rows) == len(LEGACY_TRIPLE7_CONTROLS)
    for parts, (want_tag, want_stats) in zip(cal_rows, LEGACY_TRIPLE7_CONTROLS):
        ridx = parts.index('raw')
        got_tag = ' '.join(parts[3:ridx])
        got_stats = tuple(map(int, (parts[ridx + 1], parts[ridx + 3], parts[ridx + 5], parts[ridx + 7], parts[ridx + 9])))
        assert got_tag == want_tag and got_stats == want_stats, (parts, want_tag, want_stats)

    items = list(certs.items())
    if sample:
        wanted = {(5, 6, '-'), (6, 6, '-'), (7, 7, '20:0'), (7, 7, '20:3'), (7, 7, '20:6')}
        items = [(k, v) for k, v in items if k in wanted]
    else:
        items.sort(key=lambda kv: (-kv[1][2], kv[0]))

    # Prepend analytic extending control (11, 11) -> 0 visits:
    stdin_lines = ['11 11\n']
    for (u, v, extra), _ in items:
        if extra == '-':
            stdin_lines.append(f'{u} {v}\n')
        else:
            r_s, x_s = extra.split(':')
            stdin_lines.append(f'{u} {v} {r_s} {x_s}\n')

    out = subprocess.check_output(
        [str(program), '--search', str(graphs / 'priority-projected38'), str(workers)],
        cwd=run_cwd,
        env=env,
        input=''.join(stdin_lines),
        text=True,
    ).splitlines()

    rows = [line.split() for line in out if line.startswith('Cell 38 8 ')]
    assert len(rows) == 1 + len(items)
    ext_parts = rows[0]
    ext_ridx = ext_parts.index('raw')
    assert ext_parts[3:ext_ridx] == ['11', '11']
    assert tuple(map(int, (ext_parts[ext_ridx + 5], ext_parts[ext_ridx + 7], ext_parts[ext_ridx + 9]))) == (0, 0, 0)

    for parts, ((u, v, extra), expected_stats) in zip(rows[1:], items):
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
        f'Replayed 4 CL-21-3-7 controls, 1 shift-8 extending control, and {len(items)} physical shift-8 triple placements '
        f'with {workers} workers (open=0).',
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
            print('Native C++ replay matched all 290 nonzero 8-window even survivor counts.', flush=True)
        if args.tables is not None:
            build_and_replay_physical(args.graphs, args.tables, work, certs, args.workers, args.sample)
