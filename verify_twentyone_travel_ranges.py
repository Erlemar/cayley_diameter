"""Audit signed distances and count all 21-site boards in the certified travel ranges."""

import argparse
from hashlib import sha256
from itertools import permutations
from math import factorial, prod
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_twentyone_adjacent_layers import BASE_ARCHIVE, BASE_SHA, PROJECT, SOURCE_ARCHIVE, SOURCE_SHA, build


def subset_sums(weights):
    values = [0]
    for weight in weights:
        values += [x + weight for x in values]
    return values


def travel_distribution(n):
    """Recover permanent and determinant coefficients at an exact integer radix."""
    step = factorial(n).bit_length() + 1
    radix = 1 << step
    weights = [radix**min(j, n-j) for j in range(n)]
    split = n//2
    cut = (1 << split)-1
    left, right = subset_sums(weights[:split]), subset_sums(weights[split:])
    reflected = [1 << (-j % n) for j in range(n)]
    lo, hi = subset_sums(reflected[:split]), subset_sums(reflected[split:])
    seen = bytearray(1 << n)
    permanent = orbits = 0
    for s in range(1 << n):
        if seen[s]:
            continue
        m, r = s, lo[s & cut] + hi[s >> split]
        rows = []
        size = 0
        for _ in range(n):
            rows.append(left[m & cut] + right[m >> split])
            for v in (m, r):
                if not seen[v]:
                    seen[v] = 1
                    size += 1
            m = (m >> 1) | ((m & 1) << (n-1))
            r = (r >> 1) | ((r & 1) << (n-1))
        coefficient = -size if (n-s.bit_count()) % 2 else size
        permanent += coefficient*prod(rows)
        orbits += 1
    assert all(seen)

    matrix = [[weights[(j-i) % n] for j in range(n)] for i in range(n)]
    previous = 1
    for k in range(n-1):
        pivot = matrix[k][k]
        # All leading principal determinants have constant coefficient one.
        assert pivot % radix == 1
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = pivot*matrix[i][j]-matrix[i][k]*matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    determinant = matrix[-1][-1]

    result = []
    for _ in range(n*(n//2)+1):
        permanent, total = divmod(permanent, radix)
        difference = determinant % radix
        if 2*difference > radix:
            difference -= radix
        determinant = (determinant-difference)//radix
        even, remainder = divmod(total+difference, 2)
        assert not remainder and 0 <= even <= total
        result.append((even, total-even))
    assert permanent == determinant == 0
    assert all(sum(col) == factorial(n)//2 for col in zip(*result))
    return result, orbits


def count_controls():
    for n in range(2, 9):
        counts = [[0, 0] for _ in range(n*(n//2)+1)]
        for p in permutations(range(n)):
            cost = sum(min(abs(i-v), n-abs(i-v)) for i, v in enumerate(p))
            sign = sum(x > y for i, x in enumerate(p) for y in p[i+1:]) % 2
            counts[cost][sign] += 1
        assert travel_distribution(n)[0] == list(map(tuple, counts))


def ledger():
    result = {}
    for line in (PROJECT/'twentyone_travel_checks.txt').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        cap, mode, bound, *data = line.split()
        key = int(cap), mode
        assert key not in result
        result[key] = int(bound), tuple(map(int, data))
    assert set(result) == {(cap, mode) for cap in (37, 38) for mode in ('travel', 'deficit')}
    for (cap, mode), (bound, data) in result.items():
        assert 0 <= bound <= 210 and len(data) == (4 if mode == 'travel' else 2)
        assert all(x >= 0 for x in data)
        if mode == 'travel':
            roots, visits, prefix, terminals = data
            assert roots == (12500 if cap == 37 else 23218)
            assert visits >= roots and visits >= prefix+terminals
        else:
            assert data[0] >= data[1] > 0
    return result


def audit_counts(records):
    count_controls()
    rows, orbits = travel_distribution(21)
    total = factorial(21)
    assert orbits == 50964 and rows[0] == (1, 0) and rows[-1] == (2, 0)
    assert sum(i*sum(row) for i, row in enumerate(rows)) == 110*total
    assert 2*sum((i-110)**2*sum(row) for i, row in enumerate(rows)) == 407*total
    covered = 0
    for sign, cap in enumerate((38, 37)):
        low, _ = records[cap, 'travel']
        deficit, _ = records[cap, 'deficit']
        assert low < 210-deficit
        small = sum(row[sign] for row in rows[:low+1])
        large = sum(row[sign] for row in rows[210-deficit:])
        covered += small+large
        print('Budget', cap, 'travel at most', low, small,
              'travel at least', 210-deficit, large, flush=True)
    print('Distinct certified boards in these ranges', covered, 'of', total, flush=True)
    return [sum(row) for row in rows]


def check_permanent(work, expected):
    program = work/'permanent'
    build(PROJECT/'verify_circular_travel_counts.cpp', program)
    rows = subprocess.check_output([str(program), '21'], text=True).splitlines()
    assert [tuple(map(int, row.split())) for row in rows] == list(enumerate(expected))
    print('Independent subset recurrence matched all 211 coefficients.', flush=True)


def prepare_physical(tables, caps, priced, work):
    tables = tables.resolve()
    packet_hashes = dict((name, digest) for digest, name in re.findall(
        r'^([0-9a-f]{64}) +(w4_packet_radius_[0-6]\.bin)$',
        (PROJECT/'twenty_certificate.txt').read_text(), re.MULTILINE))
    assert len(packet_hashes) == 7
    for name, digest in packet_hashes.items():
        path = tables/name
        if not path.is_file():
            raise SystemExit(f'{name} is required.')
        actual = sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(8*1024*1024), b''):
                actual.update(chunk)
        assert actual.hexdigest() == digest, name
    environment = dict(os.environ, WRAPPED4_TABLES=str(tables))
    for name, digest in ((BASE_ARCHIVE, BASE_SHA), (SOURCE_ARCHIVE, SOURCE_SHA)):
        assert sha256((PROJECT/name).read_bytes()).hexdigest() == digest
    with ZipFile(PROJECT/SOURCE_ARCHIVE) as source, ZipFile(PROJECT/BASE_ARCHIVE) as base:
        for cap in caps:
            (base if cap % 2 else source).extract(f'fourcut-masks-10-{cap%2}.bin', work)
            source.extract(f'fourcut-layer-{cap}.bin', work)
        for name in ('signed-root-counts.cpp', 'signed-hall-terminal.cpp', 'shortened_grid_profiles.txt'):
            source.extract(name, work)
        if priced:
            for name in ('w4variedchart.hpp', 'alternate-pref-checked.hpp', 'alternate-prices.hpp',
                         'uniform_bridge_prices.hpp'):
                source.extract(name, work)
            hashes = {name: digest for line in source.read('PHYSICAL-SHA256SUMS.txt').decode().splitlines()
                      for digest, name in [line.split()]}
            for width in (10, 11):
                for name in (f'w4marked{width}ends.txt', f'w4prefix-prices-{width}.bin',
                             f'alternating{width}.bin'):
                    target = tables/name
                    if not target.is_file():
                        raise SystemExit(f'{name} is required for prefix prices. Use --plain for the full search '
                                         'without those prices.')
                    assert sha256(target.read_bytes()).hexdigest() == hashes[name]
                    (work/name).symlink_to(target)
    generator = work/'signed-root-counts.cpp'
    if 36 in caps:
        # The archived layer at 36 has the same graph format. Extend the CLI guard.
        content = generator.read_text()
        assert content.count('cap<37||cap>39') == 1
        generator.write_text(content.replace('cap<37||cap>39', 'cap<36||cap>39'))
    build(generator, work/'graphs')
    for cap in sorted(caps):
        subprocess.run([str(work/'graphs'), str(work), str(cap), str(work/f'graph{cap}'),
                        str(work/'roots')], check=True)
    return environment


def replay(tables, records, work, plain):
    caps = {cap for cap, _ in records}
    low = any(mode == 'travel' for _, mode in records)
    high = any(mode == 'deficit' for _, mode in records)
    clean = (37, 'deficit') in records and records[37, 'deficit'][0] == 26
    priced = (low or clean) and not plain
    environment = prepare_physical(tables, caps, priced, work)
    programs = []
    if high and (not clean or (38, 'deficit') in records):
        programs.append(('verify_twentyone_travel_windows.cpp', 'windows', []))
    if clean:
        programs.append(('verify_twentyone_antipodal_cuts.cpp', 'cuts',
                         ['-DWRAPPED4_PRICE_PREFIXES'] if priced else []))
    if low:
        programs.append(('verify_twentyone_leakage_walk.cpp', 'low',
                         [] if plain else ['-DWRAPPED4_PRICE_PREFIXES']))
    for source, program, switches in programs:
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread',
            '-I'+str(work), '-I'+str(PROJECT), *switches, str(PROJECT/source),
            str(work/'signed-hall-terminal.cpp'), '-o', str(work/program)], check=True)
    if (38, 'deficit') in records and records[38, 'deficit'][0] > 28:
        subprocess.run([str(work/'windows'), '--check-gains'], check=True)
        control = subprocess.check_output([str(work/'windows'), str(work/'graph38'), '38', '28', 'deficit'],
                                          cwd=work, env=environment, text=True)
        assert control.splitlines()[-1].endswith('signed 12783612 charts 9705898 unresolved 0')
        print('Replayed the even deficit-28 base for one-turn descent.', flush=True)
    for (cap, mode), (bound, expected) in sorted(records.items()):
        cut_run = clean and cap == 37 and mode == 'deficit'
        if mode == 'travel':
            command = [work/'low', work/f'graph{cap}', str(cap), str(bound), '0', '1']
        elif cut_run:
            command = [work/'cuts', work/f'graph{cap}', str(cap), str(bound)]
        else:
            command = [work/'windows', work/f'graph{cap}', str(cap), str(bound), mode]
            if cap == 37 and bound == 24:
                command.append('--plain')
            if cap == 38 and bound > 28:
                command.append('--odd-neighbor')
        result = subprocess.check_output(list(map(str, command)), text=True, cwd=work, env=environment)
        if cut_run:
            lines = [v for v in result.splitlines() if v.startswith(('Offset', 'All seams crossed'))]
            assert len(lines) == 5
            counted = []
            for index, row in enumerate(lines):
                if index < 4:
                    match = re.fullmatch(rf'Offset {9+index//2} triple {index%2} visits (\d+) prefix (\d+) '
                                         r'signed (\d+) charts (\d+) unresolved 0', row)
                    assert match, row
                    visits, prefixes, signed, charts = map(int, match.groups())
                    assert visits >= signed >= charts and (not plain or prefixes == 0)
                else:
                    match = re.fullmatch(r'All seams crossed candidates (\d+) tested (\d+) charts (\d+) '
                                         r'unresolved 0', row)
                    assert match, row
                    candidates, signed, charts = map(int, match.groups())
                    assert candidates >= signed >= charts
                counted.append((signed, charts))
            totals = tuple(map(sum, zip(*counted)))
            assert (all(a >= b for a, b in zip(totals, expected)) if plain else totals == expected)
            print('\n'.join(lines), flush=True)
            continue
        line = result.strip().splitlines()[-1]
        if mode == 'travel':
            match = re.fullmatch(rf'Budget {cap} travel <= {bound} roots (\d+) visits (\d+) '
                                 r'prefix (\d+) charts (\d+) unresolved 0', line)
        else:
            match = re.fullmatch(rf'Budget {cap} deficit <= {bound} visits(?: \d+){{22}} '
                                 r'signed (\d+) charts (\d+) unresolved 0', line)
        assert match, line
        observed = tuple(map(int, match.groups()))
        if mode == 'travel' and plain:
            roots, visits, prefix, terminals = observed
            assert (roots, prefix) == (expected[0], 0) and visits >= expected[1] and terminals >= expected[3]
        else:
            assert observed == expected, line
        print(line, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--count-source', action='store_true', help='also recompute the permanent by subsets')
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--plain', action='store_true', help='repeat the searches without partial-assignment prices')
    parser.add_argument('--cap', type=int, choices=(37, 38))
    parser.add_argument('--mode', choices=('travel', 'deficit'))
    args = parser.parse_args()
    if (args.cap or args.mode or args.plain) and not args.replay:
        parser.error('--cap and --mode select a physical replay')
    claims = ledger()
    expected = audit_counts(claims)
    with TemporaryDirectory() as temp:
        work = Path(temp)
        if args.count_source:
            check_permanent(work, expected)
        if args.replay:
            chosen = {k: v for k, v in claims.items() if args.cap in (None, k[0])
                      and args.mode in (None, k[1])}
            replay(args.replay, chosen, work, args.plain)
