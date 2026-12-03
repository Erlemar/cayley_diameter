"""Check signed 21-site bounds under changes to a rotation, including literal terminals."""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import comb, factorial
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_twentyone_adjacent_layers import (
    BASE_ARCHIVE, BASE_SHA, PROJECT, SOURCE_ARCHIVE, SOURCE_SHA, build, support_orbits,
)
from wrapped4_rotation_words import rotation_distance
from wrapped4_layers import layer_counts


def derangements(m):
    return sum((-1)**j * (factorial(m)//factorial(j)) for j in range(m+1))


def order_counts(m):
    # det(J-I) = (-1)^(m-1)(m-1) is even count minus odd count.
    if m == 0:
        return 1, 0
    total = derangements(m)
    even = (total+(-1)**(m-1)*(m-1))//2
    return even, total-even


def even_with_consecutive_cycle(n, moved):
    """Count even permutations with a removable consecutive four-cycle in their cycle decomposition."""
    total = 0
    for k in range(1, moved//4+1):
        windows = n*comb(n-3*k, k)//(n-3*k)
        rest = comb(n-4*k, moved-4*k)*order_counts(moved-4*k)[k%2]
        total += (-1)**(k+1)*windows*2**k*rest
    return total


def check_consecutive_cycle_count():
    n = 8
    controls = Counter()
    for p in permutations(range(n)):
        if sum(x > y for i, x in enumerate(p) for y in p[i+1:])%2:
            continue
        if any(all(p[(i+j)%n] == (i+(j+d)%4)%n for j in range(4))
               for i in range(n) for d in (-1, 1)):
            controls[sum(i != v for i, v in enumerate(p))] += 1
    assert all(controls[m] == even_with_consecutive_cycle(n, m) for m in range(n+1))
    assert [even_with_consecutive_cycle(21, m) for m in range(10, 14)] == [
        70171920, 754401648, 7574707140, 68128796736]


@cache
def defect_counts(m):
    counts = Counter()
    for p in permutations(range(m)):
        if any(i == v for i, v in enumerate(p)):
            continue
        defect = sum(abs(i-v) for i, v in enumerate(p))
        defect -= sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        counts[defect] += 1
    return counts


def literal_words():
    bank = {}
    for line in (PROJECT/'twentyone_rotation_support_words.txt').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        header, board, letters = line.split('|')
        cap, m, b = map(int, header.split())
        board = tuple(map(int, board.split()))
        word = tuple(map(int, letters.split()))
        assert sorted(board) == list(range(21)) and 0 <= b <= 10
        assert sum(v != (i+b)%21 for i, v in enumerate(board)) == m
        parity = sum(x > y for i, x in enumerate(board) for y in board[i+1:])%2
        assert cap in (36, 37, 38) and len(word) <= cap and len(word)%2 == cap%2 == parity
        p = list(board)
        for letter in word:
            assert 1 <= abs(letter) <= 21
            i = abs(letter)-1
            j, k, l = (i+1)%21, (i+2)%21, (i+3)%21
            if letter > 0:
                p[i], p[j], p[k], p[l] = p[j], p[k], p[l], p[i]
            else:
                p[i], p[j], p[k], p[l] = p[l], p[i], p[j], p[k]
        key = cap, m, b, board
        assert p == list(range(21)) and key not in bank
        bank[key] = len(word)
    return bank


def claims():
    words = literal_words()
    by_case = Counter((cap, m, b) for cap, m, b, _ in words)
    records = {}
    for line in (PROJECT/'twentyone_rotation_support_counts.txt').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        mode, m, b, supports, orders, *counts = map(int, line.split())
        assert len(counts) == 8 and mode in (0, 1, 2)
        assert (mode, m, b) not in records and all(x >= 0 for x in counts)
        assert 2*supports == support_orbits(21, m)+comb(10, m//2)
        even, odd = order_counts(m)
        if mode:
            odd = 0
        if mode == 2:
            even = defect_counts(m)[4]
        assert orders == even+odd
        for sign, count in enumerate((even, odd)):
            row = counts[4*sign:4*sign+4]
            cap = 36 if mode else 38-sign
            assert sum(row) == supports*count
            if count:
                assert row[-1] == by_case[cap, m, b]
            if mode:
                assert not row[0]
        records[mode, m, b] = (supports, orders, *counts)

    tight_widths = (*range(6), 10)
    assert {(m, b) for mode, m, b in records if mode == 1} == {
        (m, b) for m in range(3, 7) for b in tight_widths}
    fourth_rows = {(m, b) for mode, m, b in records if mode == 2}
    assert fourth_rows == {(m, b) for m in (7, 8) for b in (9, 10)}
    greatest = max((m for mode, m, _ in records if not mode), default=6)
    assert greatest == 9
    assert {(m, b) for mode, m, b in records if not mode} == {
        (m, b) for m in range(7, greatest+1) for b in range(11)}
    assert sum(row[-1]+row[5] for row in records.values()) == len(words)
    for b in range(6, 10):
        assert (b*(21-b)+4)//3 <= 37
    assert [b for b in range(21) if rotation_distance(21, b) > 36] == [10, 11]
    assert all(rotation_distance(21, b) == 38 for b in (10, 11))
    assert 21*sum(comb(21, m)*order_counts(m)[0] for m in range(3, 7)) == 158829531
    assert layer_counts(21, 4) == [2, 420, 29262, 1021860, 21611170]
    noncentral = sum(comb(21, m)*defect_counts(m)[4] for m in range(2, 9))
    central = sum(comb(21, m)*defect_counts(m)[6] for m in range(2, 7))
    assert 2*(1+noncentral+central) == 29694380
    check_consecutive_cycle_count()
    for mode, name in enumerate(('signed 37/38', 'even 36', 'fourth defect 36')):
        rows = [row for (k, _, _), row in records.items() if k == mode]
        print('Mode', name, 'representative tests',
              sum(row[0]*row[1] for row in rows), 'literal words',
              sum(row[-1]+row[5] for row in rows), flush=True)
    print('Replayed', len(words), 'literal words in', sum(words.values()), 'turns', flush=True)
    print('All boards through', greatest, 'changed sites',
          21*sum(comb(21, m)*derangements(m) for m in range(greatest+1)), flush=True)
    return records, words


def replay(tables, selected, words, sample):
    tables = tables.resolve()
    if any(not (tables/f'w4_packet_radius_{i}.bin').is_file() for i in range(7)):
        raise SystemExit('Seven twelve-site packet tables are required.')
    for archive, digest in ((BASE_ARCHIVE, BASE_SHA), (SOURCE_ARCHIVE, SOURCE_SHA)):
        assert sha256((PROJECT/archive).read_bytes()).hexdigest() == digest
    environment = dict(os.environ, WRAPPED4_TABLES=str(tables))
    with TemporaryDirectory() as directory:
        work = Path(directory)
        caps = {37, *(36 if mode else 38 for mode, _, _ in selected)}
        with ZipFile(PROJECT/SOURCE_ARCHIVE) as source, ZipFile(PROJECT/BASE_ARCHIVE) as base:
            for cap in caps:
                (base if cap%2 else source).extract(f'fourcut-masks-10-{cap%2}.bin', work)
                source.extract(f'fourcut-layer-{cap}.bin', work)
            source.extract('shortened_grid_profiles.txt', work)
            generator = source.read('signed-root-counts.cpp').decode()
        # The identical graph construction applies at 36. Extend its CLI range by one.
        assert generator.count('cap<37||cap>39') == 1
        (work/'graphs.cpp').write_text(generator.replace('cap<37||cap>39', 'cap<36||cap>39'))
        build(work/'graphs.cpp', work/'graphs')
        for cap in sorted(caps):
            subprocess.run([str(work/'graphs'), str(work), str(cap), str(work/f'graph{cap}'),
                            str(work/'roots')], check=True)
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread',
                        str(PROJECT/'verify_twentyone_rotation_support.cpp'),
                        str(PROJECT/'verify_twentyone_rotation_charts.cpp'),
                        '-o', str(work/'support')], check=True)
        for (mode, m, b), (supports, orders, *counts) in sorted(selected.items()):
            parts = 251 if sample else 1
            command = [str(work/'support'), str(work/'graph37'),
                       str(work/('graph36' if mode else 'graph38')),
                       str(m), str(b), '0', str(parts)]
            if mode == 1:
                command.append('--even-36')
            if mode == 2:
                command.append('--defect-four-36')
            output = subprocess.check_output(command, cwd=work, env=environment, text=True)
            seen = set()
            lines = output.splitlines()
            for line in lines[:-1]:
                if not line.startswith('Open '):
                    assert len(tuple(map(int, line.split()))) == 2
                    continue
                board = tuple(map(int, line.split()[1:]))
                sign = sum(x > y for i, x in enumerate(board) for y in board[i+1:])%2
                key = (36 if mode else 38-sign, m, b, board)
                assert key in words and key not in seen
                seen.add(key)
            assert lines[-1].startswith('Done ')
            result = tuple(map(int, lines[-1].split()[1:]))
            used = (supports+parts-1)//parts
            assert result[:7] == (m, b, 0, parts, supports, used, orders)
            assert len(result) == 15 and result[10]+result[14] == len(seen)
            per_sign = (orders, 0) if mode else order_counts(m)
            for sign, per_support in enumerate(per_sign):
                expected = 0 if mode and sign else used*per_support
                assert sum(result[7+4*sign:11+4*sign]) == expected
            if not sample:
                assert result[7:] == tuple(counts)
            print('Replayed mode', mode, 'moved', m, 'width', b, 'orders', used*orders,
                  'literal words', len(seen), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--sample', action='store_true', help='one of 251 support shards')
    parser.add_argument('--even-36', action='store_true', help='select the radius-36 replay')
    parser.add_argument('--moved', type=int)
    parser.add_argument('--width', type=int)
    args = parser.parse_args()
    all_records, all_words = claims()
    if args.replay:
        chosen = {key: row for key, row in all_records.items()
                  if (not args.even_36 or key[0]) and (args.moved is None or key[1] == args.moved)
                  and (args.width is None or key[2] == args.width)}
        if not chosen:
            parser.error('No completed row matches.')
        replay(args.replay, chosen, all_words, args.sample)
