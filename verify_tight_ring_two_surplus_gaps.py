"""Certify every number of neutral pairs in a strict two-surplus lift at small population difference."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_crossing_surplus import Chart, local_action, merge, physical, shifted
from verify_tight_ring_one_surplus import action_price, component
from verify_tight_ring_ordered_tiles import rectangle_cost
from verify_tight_ring_two_surplus import ordinary_peak
from verify_tight_ring_two_surplus_counts import counts


HERE = Path(__file__).resolve().parent
NEUTRAL = (1, 0)
CLAIMS = {
    0: ('477d94c9b8da15cdc00f46a74beb81f7b2778e260187c68acbfb2aed3e45969e',
        (28,4308,5747,6,469,7815,28), 8292),
    1: ('a93636c757383c55ef6ada23e1865b062f42f76e095984a4609f92509fb680c9',
        (74,33804,37678,14,796,11259,29), 23712),
    2: ('ca1a3c3e60a3c4e413640d45a87683a1761f75b32c08b7c07414057b3f69f90d',
        (189,320814,392478,31,1754,25253,29), 65940),
    3: ('0e2b3f40987d80ac32b1a7e34c7dbb3e0d1c3c7563d54dec88058b134da33e73',
        (441,2480226,3785617,62,19565,491261,30), 167228),
}


@cache
def populations(atom):
    q = sum(x > i for i, x in enumerate(atom))
    k = len(atom) - q
    return q, k, sum(max(0, x - i) for i, x in enumerate(atom)) - k


def atoms(difference):
    result = set()
    for k in range(1, difference + 4):
        result.add(component(k, 0))
        result.update(component(k, j) for j in range(1, k + 1))
        for a, b in combinations(range(1, k + 2), 2):
            v = [None] * (k + 3)
            v[0], v[a], v[b] = a, b, k + 2
            targets = iter(i for i in range(k + 3) if i not in (a, b, k + 2))
            for i in range(k + 3):
                if v[i] is None:
                    v[i] = next(targets)
            result.add(tuple(v))
        for a in range(1, k):
            for x in (False, True):
                for y in (False, True):
                    result.add(ordinary_peak(k, a, x, y))
    return sorted(result)


def literal_atoms(difference):
    result = set()
    for n in range(2, difference + 7):
        for v in permutations(range(n)):
            if any(i == x for i, x in enumerate(v)):
                continue
            if any(max(v[:i]) == i - 1 for i in range(1, n)):
                continue
            _, k, surplus = populations(v)
            if k - 1 <= difference + 2 and 0 <= surplus <= 2:
                result.add(v)
    return result


def skeletons(difference, catalog):
    special = [(i, *populations(v)) for i, v in enumerate(catalog) if v != NEUTRAL]
    result = set()

    def visit(sequence, delta, surplus, weight):
        if delta == difference and surplus == 2:
            result.add(min(sequence[i:] + sequence[:i] for i in range(len(sequence))))
        for i, q, k, e in special:
            if surplus + e <= 2 and weight + k - 1 <= difference + 2:
                visit(sequence + (i,), delta + k - q, surplus + e, weight + k - 1)

    visit((), 0, 0, 0)
    return sorted(result)


def labeled_counts(d, catalog, cases):
    # Mark the start of one of the non-neutral components. Its site can be
    # chosen in n ways. Exactly this many anchors give the same cyclic word.
    for m in (*range(4, 21), 50):
        n = 2 * m + d
        total = 0
        for seq in cases:
            neutral = m - sum(populations(catalog[i])[0] for i in seq)
            if neutral < 0:
                continue
            h = len(seq)
            multiplicity = sum(seq[i:] + seq[:i] == seq for i in range(h))
            value, remainder = divmod(n * comb(neutral + h - 1, h - 1), multiplicity)
            assert not remainder
            total += value
        assert total == sum(counts(n, m)[:3]), (n, m, total)


def shape(seq, catalog):
    v = []
    q = 0
    for i in seq:
        atom = catalog[i]
        start = len(v)
        v.extend(start + y for y in atom)
        q += populations(atom)[0]
    return q, len(v) - q, tuple(v)


def read_charts(d, catalog, expected_digest=None):
    compressed = HERE / f'two_surplus_gap_charts_{d}.txt.gz'
    return read_chart_file(compressed,catalog,expected_digest or CLAIMS[d][0])


def read_chart_file(compressed,catalog,expected_digest):
    bank = {}
    literal = guard = 0
    data = compressed.read_bytes()
    assert sha256(data).hexdigest() == expected_digest
    for line in decompress(data).decode().splitlines():
        head, f, b = line.split('|')
        raw, q0, k0, c0, kind = head.split()
        seq = tuple(map(int, raw.split('_')))
        q, k, v = shape(seq, catalog)
        assert seq not in bank and (q, k) == (int(q0), int(k0))
        n = q + k
        cost = int(c0)
        front, back = tuple(map(int, f.split())), tuple(map(int, b.split()))
        p = [(y + q) % n for y in v]
        if kind == 'word':
            assert len(front) + len(back) == cost
            assert all(1 <= abs(g) <= n - 3 for g in front + back)
            physical(p, list(front) + list(shifted(back, q, n)))
            literal += cost
        else:
            assert kind == 'action' and len(front) == len(back) == n
            assert action_price(front) + action_price(back) == cost
            middle = [0] * n
            for i, y in enumerate(front):
                middle[y] = p[i]
            assert tuple((middle[(i + q) % n] - q) % n for i in range(n)) == back
            guard += 1
        bank[seq] = (q, k, cost, kind, front, back)
    neutral = catalog.index(NEUTRAL)
    assert bank[(neutral,) * 6][:3] == (6, 6, 12)
    assert all((i,) in bank for i in range(len(catalog)))
    return bank, literal, guard


def growth_control(catalog, seq, bank):
    neutral = catalog.index(NEUTRAL)
    longest = max(map(len, bank))
    gap = min(range(len(seq)), key=lambda i: seq[i])
    # Choose a long gap so every partition has a boundary in its interior or at its end.
    word = seq[:gap + 1] + (neutral,) * longest + seq[gap + 1:]
    q, k, _ = shape(word, catalog)
    n = q + k
    cap = (n * n // 4 + 4) // 3

    @cache
    def chart(s):
        q, k, _ = shape(s, catalog)
        best = bank[s][2] if s in bank else 10**7
        split = 0
        for i in range(1, len(s)):
            c1, _, q1, k1 = chart(s[:i])
            c2, _, q2, k2 = chart(s[i:])
            price = c1 + c2 + rectangle_cost(k1, q2) + rectangle_cost(k2, q1)
            if price < best:
                best, split = price, i
        return best, split, q, k

    for start in range(len(word)):
        order = word[start:] + word[:start]
        if chart(order)[0] <= cap:
            break
    else:
        raise AssertionError('Missing chart for an independent long-gap example')

    def leaves(s, offset=0):
        cut = chart(s)[1]
        if not cut:
            return [offset]
        return leaves(s[:cut], offset) + leaves(s[cut:], offset + cut)

    length = len(word)
    insert = next(i for i in leaves(order) if ((i + start - gap - 1) % length) <= longest)

    def leaf(s, at, total):
        q, k, _, kind, f, b = bank[s]
        if kind == 'word':
            f, b = (list(shifted(moves, at, total)) for moves in (f, b))
        else:
            f, b = (local_action(moves, at, total) for moves in (f, b))
        return Chart(q + k, q, f, b)

    def realize(s, i, at, grow, total):
        cut = chart(s)[1]
        if cut:
            left = realize(s[:cut], i, at, grow, total)
            right = realize(s[cut:], i + cut, at + left.size, grow, total)
            return merge(left, right, at, total)
        if grow and i == insert:
            return merge(leaf((neutral,) * 6, at, total), leaf(s, at + 12, total), at, total)
        return leaf(s, at, total)

    used = 0
    for grow in (False, True):
        x = order[:insert] + (neutral,) * (6 if grow else 0) + order[insert:]
        q, k, v = shape(x, catalog)
        total = q + k
        result = realize(order, 0, 0, grow, total)
        moves = result.front + list(shifted(result.back, q, total))
        assert result.size == total and result.lower == q
        assert len(moves) <= (total * total // 4 + 4) // 3
        physical([(y + q) % total for y in v], moves)
        used += len(moves)
    chart.cache_clear()
    return used


def verify(d, kernel, work, growth, workers, receipt):
    catalog = atoms(d)
    if d <= 3:
        assert set(catalog) == literal_atoms(d)
    cases = skeletons(d, catalog)
    labeled_counts(d, catalog, cases)
    bank, turns, guards = read_charts(d, catalog)
    tiles = work / 'prices'
    with tiles.open('w') as out:
        for seq, (q, k, price, *_) in bank.items():
            print(q, k, price, *seq, file=out)
    if receipt:
        rows = receipt.read_text().splitlines()
    else:
        lanes = [[] for _ in range(min(workers,len(cases)))]
        loads = [0]*len(lanes)
        for i in sorted(range(len(cases)),key=lambda j: -len(cases[j])):
            lane = min(range(len(lanes)), key=loads.__getitem__)
            lanes[lane].append(i)
            loads[lane] += 6**len(cases[i])
        def run_lane(j):
            jobs = work/f'circles-{j}'
            with jobs.open('w') as out:
                for i in lanes[j]:
                    print(i,*cases[i],file=out)
            command = [kernel,tiles,jobs,str(catalog.index(NEUTRAL)),'1']
            return subprocess.check_output(command,text=True).splitlines()
        with ThreadPoolExecutor(max_workers=len(lanes)) as pool:
            rows = [row for lane in pool.map(run_lane,range(len(lanes))) for row in lane]
        assert all(row.startswith('Family ') for row in rows)
        rows.sort(key=lambda row:int(row.split()[1]))
    assert len(rows) == len(cases)
    totals = Counter()
    for i, (row, seq) in enumerate(zip(rows, cases)):
        tag, key, seeds, visits, small, open_count, grown = row.split()
        assert tag == 'Family' and int(key) == i and int(open_count) == 0
        assert int(seeds) == 6**len(seq) and int(visits) == int(seeds) + int(grown)
        totals.update(seeds=int(seeds), visits=int(visits), small=int(small))
    assert (len(cases), totals['seeds'], totals['visits'], totals['small'],
            len(bank)-guards, turns, guards) == CLAIMS[d][1]
    print('Difference', d, 'cyclic patterns', len(cases), 'base residues', totals['seeds'],
          'representatives', totals['visits'], 'small-size uses', totals['small'], 'literal charts',
          len(bank)-guards, 'turns', turns, 'guarded charts', guards, flush=True)
    if growth:
        moves = sum(growth_control(catalog, seq, bank) for seq in cases)
        assert moves == CLAIMS[d][2]
        print('Replayed base and grown physical boards', 2*len(cases), 'turns', moves, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--difference', type=int, choices=sorted(CLAIMS))
    parser.add_argument('--growth-controls', action='store_true')
    parser.add_argument('--program', type=Path)
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--audit-receipt',type=Path,help='audit an existing exhaustive search receipt for one difference')
    args = parser.parse_args()
    if args.workers<1 or (args.audit_receipt and args.difference is None):
        parser.error('Use positive workers and specify the difference when auditing a receipt.')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        kernel = args.program.resolve() if args.program else work / 'neutral-gaps'
        if not args.program:
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-std=c++17', '-O3',
                            HERE / 'verify_tight_ring_two_surplus_gaps.cpp', '-o', kernel], check=True)
        for d in ((args.difference,) if args.difference is not None else sorted(CLAIMS)):
            verify(d, kernel, work, args.growth_controls, args.workers, args.audit_receipt)
