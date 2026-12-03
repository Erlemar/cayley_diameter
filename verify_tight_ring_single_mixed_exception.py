"""Check one exceptional interval among swapped pairs and oriented triples at offsets |2q-n|=5,6."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
import gzip
from itertools import permutations, product
from pathlib import Path
import os
import shlex
import string
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_crossing_surplus import Chart, local_action, merge
from verify_tight_ring_one_surplus import action_price, component
from verify_tight_ring_ordered_tiles import physical, shifted
from verify_tight_ring_two_surplus import error
from verify_tight_ring_two_marks_sparse import patterns
from wrapped4_intervals import check
from verify_pair_triple_charts import seed_prices

BANK = Path(__file__).with_name('tight_ring_mixed_exception_charts.txt.gz')
ABC = {'A': (1, 0), 'B': (1, 2, 0), 'C': (2, 0, 1)}
# The unconditional row of (193), in increasing order of 2E-v.
COMPANION = (21, 18, 18, 12, 9, 12, 9, 9, 6, 6, 6, 6, 6,
             6, 6, 6, 6, 6, 9, 9, 12, 12, 15, 15, 21)


def inverse_order(order):
    return tuple(order.index(i) for i in range(len(order)))


def exceptional_orders():
    orders = set(permutations(range(4)))
    for width in (5, 6):
        ordinary = component(width - 1, 0)
        marked = [component(width - 2, j) for j in range(1, width - 1)]
        for order in [ordinary, *marked]:
            orders.update((order, inverse_order(order)))
    return sorted(orders, key=lambda p: (len(p), p))


ORDERS = exceptional_orders()
TAGS = ''.join(c for c in string.ascii_letters + string.digits if c not in ABC)[:len(ORDERS)]
ATOM = {**ABC, **dict(zip(TAGS, ORDERS))}
NAME = {v: k for k, v in ATOM.items()}
INVERSE = str.maketrans({k: NAME[inverse_order(v)] for k, v in ATOM.items()})
FLANKS = tuple(''.join(p) for p in product(ABC, repeat=2))


@cache
def permutation(word):
    values = []
    for c in word:
        start = len(values)
        values.extend(start + j for j in ATOM[c])
    return tuple(values)


def read_charts(lines):
    """All rows are literal sorting words. For widths four and five also try every guarded embedding."""
    charts = {}
    for line in lines:
        header, front, back = line.split('|')
        w, e, k, cost = header.split()
        e, k, cost = map(int, (e, k, cost))
        f, b = tuple(map(int, front.split())), tuple(map(int, back.split()))
        p = permutation(w)
        assert 6 <= len(p) == e + k <= 13 and len(f) + len(b) == cost
        assert sum(c in TAGS for c in w) == 1 and (w, e) not in charts
        check((p, e, f, b))
        charts[w, e] = cost, f, b
    for tag in TAGS:
        p = ATOM[tag]
        if len(p) >= 6:
            continue
        for e in range(len(p) + 1):
            action = tuple((x + e) % len(p) for x in p)
            charts[tag, e] = action_price(action), None, None
    return charts


def check_cases(charts, immediate=False):
    @cache
    def best_window(w, q, n, pair_parity):
        p = permutation(w)
        width = len(p)
        v = n - width
        assert v >= 22
        special = next(ATOM[c] for c in w if c in TAGS)
        inversions = sum(x > y for i, x in enumerate(special) for y in special[i + 1:])
        sign = (q * (n - 1) + pair_parity + inversions) % 2
        cap = (n * n // 4 + 4) // 3
        for e in range(q % 3, width + 1, 3):
            key = w, e
            if key not in charts:
                continue
            big = q - e
            t = 2 * big - v
            if abs(t) > 12:
                continue
            assert big % 3 == 0 and min(big, v - big) >= 5
            companion = COMPANION[12 + t]
            companion -= (companion - 3 * (pair_parity - w.count('A'))) % 6
            charge = 3 * charts[key][0] - e * (width - e)
            charge += companion + error(e, v - big) + error(width - e, big)
            bound = (q * (n - q) + charge) // 3
            bound -= (bound - sign) % 2
            if bound <= cap:
                return key
        return None

    strict_four = tuple(NAME[order] for order in (component(3, 0), component(2, 1), component(2, 2)))
    special_tags = strict_four if immediate else TAGS
    flanks = tuple(ABC) if immediate else FLANKS
    used = set()
    counts = Counter()
    for d in (5, 6):
        for phase in range(6):
            m = next(k for k in range(1, 30) if 2 * k + d >= 34 and k % 6 == phase)
            n = 2 * m + d
            for tag, left, right in product(special_tags, flanks, flanks):
                limit = 13 if d == 5 and ATOM[tag] == (3, 2, 1, 0) else 12
                windows = {left[i:] + tag + right[:j]
                           for i in range(len(left) + 1) for j in range(len(right) + 1)}
                windows = sorted((w for w in windows if len(permutation(w)) <= limit),
                                 key=lambda w: (len(permutation(w)), w))
                for parity in (0, 1):
                    for w in windows:
                        found = best_window(w, m, n, parity)
                        if not found:
                            found = best_window(w.translate(INVERSE), n - m, n, parity)
                        if found:
                            used.add(found)
                            counts[d] += 1
                            break
                    else:
                        raise AssertionError((d, m, parity, ATOM[tag], left, right))
    assert counts == ({5: 324, 6: 324} if immediate else {5: 40824, 6: 40824})
    return used, counts


def remaining_lists():
    atoms = sorted({component(k, j) for k in range(1, 10) for j in range(k + 1)})
    total = 0
    for d, t in ((5, 4), (5, 5), (6, 6)):
        cases = patterns(d, t, atoms)
        shapes = Counter()
        for row in cases:
            special = tuple(sorted(len(atoms[i]) for i in row if len(atoms[i]) > 3))
            assert sum(w - 3 for w in special) == d + 2 - t
            if len(special) <= 1:
                assert all(atoms[i] in ORDERS for i in row if len(atoms[i]) > 3)
                continue
            shapes[special] += 1
        roots = sum(shapes.values()) * 6**(t + 2)
        total += roots
        print('Multiple-long cyclic lists before the shard tests', (d, t),
              sorted(shapes.items()), 'initial residues', roots)
    assert total == 298131840
    print('Initial residues across these three tables before the shard tests', total)


def physical_joins(charts):
    """Place each chart on both sides of an arbitrary companion, including small guarded operations."""
    controls = turns = 0
    other = 'ACBBACACBCBA'
    for (w, e), (upper, front, back) in charts.items():
        width = len(permutation(w))
        n = width + len(permutation(other))
        for before in (False, True):
            site = 0 if before else n - width
            if front is None:
                action = tuple((x + e) % width for x in permutation(w))
                local = Chart(width, e, local_action(action, site, n), [])
            else:
                local = Chart(width, e, list(shifted(front, site, n)), list(shifted(back, site, n)))
            assert len(local.front) + len(local.back) <= upper
            start = width if before else 0
            companion = None
            for c in other:
                atom = Chart(len(ATOM[c]), 2 if c == 'B' else 1, [], [])
                companion = atom if companion is None else merge(companion, atom, start, n)
            assert companion.size == len(permutation(other))
            big = companion.lower
            joined = (merge(local, companion, 0, n) if before else merge(companion, local, 0, n))
            order = permutation(w + other if before else other + w)
            word = joined.front + list(shifted(joined.back, joined.lower, n))
            physical([(x + joined.lower) % n for x in order], word)
            toll = error(e, companion.size - big) + error(width - e, big)
            baseline = e * (companion.size - big) + (width - e) * big
            assert 3 * (len(word) - upper - len(companion.front) - len(companion.back)) <= baseline + toll
            controls += 1
            turns += len(word)
    return controls, turns


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-companion', action='store_true',
                        help='Replay the original pair/triple dictionary and its all-length induction (193).')
    args = parser.parse_args()
    if args.rebuild_companion:
        seeds, size = seed_prices()
        assert size == 2679 and len(seeds) == 7692
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / 'companion'
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                            BANK.with_name('pair_triple_charts.cpp'), '-o', exe], check=True)
            inputs = ''.join(f'{w} {e} {v}\n' for (w, e), v in sorted(seeds.items()))
            lines = subprocess.check_output([exe, tmp, 'companion'], text=True, input=inputs).splitlines()
            prefix, *row = lines[-1].split()
            assert prefix == 'Companion' and len(row) == 25
            assert all(int(observed) <= cap for observed, cap in zip(row, COMPANION))
            print(*lines, sep='\n', flush=True)
    assert Counter(map(len, ORDERS)) == {4: 24, 5: 8, 6: 10}
    with gzip.open(BANK, 'rt') as stream:
        charts = read_charts(stream)
    used, counts = check_cases(charts)
    short, _ = check_cases(charts, immediate=True)
    literal = {k for k, (_, f, _) in charts.items() if f is not None}
    assert literal <= used | short
    print('Exceptional orders by width', dict(sorted(Counter(map(len, ORDERS)).items())))
    print('Difference five and six signed contexts', counts[5], counts[6])
    print('Literal charts', len(literal), 'turns', sum(charts[k][0] for k in literal),
          'guarded prices', len(charts) - len(literal))
    print('Physical joins and signed turns', *physical_joins(charts))
    remaining_lists()


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
