"""Check the all-length price bounds and quota reductions for a ten- or eleven-site bin.

Pass the three text tables produced by verify_wide_bin_prices.cpp, in order of width.
"""
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
from random import Random
import sys

import numpy as np

from verify_stable_rate import ordered_band_bound
from verify_unbuffered_exteriors import SmallExterior, exterior_fees, same_sign_pairs
from wrapped4_exchange_intervals import ExchangePrices, HARD, ORDERS, TWIST, adjacent_pairs, cost, guarded_pairs, undo
from wrapped4_irregular_marked_triples import representatives


# The rows bound the additional charge for cycles of lengths 2, 3, 4, 5,
# and at least 6. Columns use the smaller of the two blank widths.
EXTRA = {
    10: ((6, 3, 2, 3), (3, 3, 2, 0), (3, 0, -1, 0), (0, 0, -1, -3), (0, -3, -4, -3)),
    11: ((6, 5, 3, 3, 2), (6, 2, 0, 0, 2), (3, 2, 0, 0, -1), (3, -1, -3, -3, -1),
         (0, -1, -3, -3, -4)),
}


def table(w, path):
    rows = np.loadtxt(path, dtype=np.int32)
    keys = [(a, b, c, e) for a, b, c in combinations(range(w), 3) for e in range(w-2)]
    assert np.array_equal(rows[:, :4], keys)
    bank = rows[:, 4:].reshape(comb(w, 3), w-2, 6, 6)
    assert np.array_equal(bank, bank[:, ::-1].transpose(0, 1, 3, 2))
    return bank


def products(left, right):
    return np.stack([(x[:, :, None]+y[t][None, :, :]).min(axis=1)
                     for x, y, t in product(left, right, TWIST)])


def closed(rows):
    return int(rows[:, np.arange(6), TWIST].min(axis=-1).max())


def verify_cycle_prices(banks):
    ordinary = representatives(banks[9][:, ::3]-np.array([9, 10, 9])[None, :, None, None])
    assert len(ordinary) == 25
    letters = {(w, e): representatives(banks[w][:, e]) for w in (10, 11)
               for e in range((w-3)//2+1)}
    current = ordinary
    for regular_length in range(1, 15):
        length = regular_length+1
        for (w, e), matrices in letters.items():
            k = w-3
            v = 3*closed(products(current, matrices))-3*k-e*(k-e)-3*length
            assert v <= EXTRA[w][min(length, 6)-2][e]
        if regular_length == 11:
            previous = {row.tobytes() for row in current}
        if regular_length == 14:
            assert {(row-2).tobytes() for row in current} == previous
        else:
            current = representatives(products(current, ordinary))


def verify_quotas():
    # Twice the width displacement is u, twice the coarse imbalance is v.
    # R can be reduced to 0 or 3; |v| above 9 translates the cost exactly.
    cases = 0
    for w in (10, 11):
        k = w-3
        for length, row in enumerate(EXTRA[w], 2):
            for m in range(length, 13):
                for p in range(1, m):
                    v = 2*p-m
                    if abs(v) > 9:
                        continue
                    for r in (0, 3):
                        n = 9*m+w-9+r
                        limit = n*n//4
                        for u in range(-9, 10):
                            if (n+u) % 2:
                                continue
                            b = (n+u)//2
                            if not 3*p <= b <= 3*p+6*m+w-9+r:
                                continue
                            scores = []
                            for e in range(b % 3, k+1, 3):
                                change = max(0, abs(u-3*v+k-2*e)-r)
                                assert change % 6 == 0
                                if change <= 6*(m-1):
                                    scores.append(change+row[min(e, k-e)])
                            correction = min(scores)-3*abs(v)-3*max(0, length-2-abs(v))
                            total = b*(n-b)+correction
                            budget = 3*((limit+4)//3)
                            assert total <= budget
                            assert total+3 <= budget or (length == 2 and v == 0 and abs(u) <= 2)
                            cases += 1
    print(f'{cases} central quota cases passed')


def verify_exteriors(banks):
    residual = set()
    for n in range(19, 117):
        if n % 3 == 0:
            continue
        for m in range(2, n//9+1):
            fixed = n-3*m
            for b in range(3*(m-1)):
                for a in range(n):
                    v = min((a-b) % n, (b-a) % n)
                    if not v:
                        continue
                    pairs = min(same_sign_pairs(v, j, v)+same_sign_pairs(n-v, fixed-j, v)
                                for j in range(max(0, fixed+v-n), min(v, fixed)+1))
                    bound = (a*(n-a)-(fixed+1)//2-pairs+ordered_band_bound(a)
                             +ordered_band_bound(n-1-a))//3
                    if bound > (n*n//4+4)//3:
                        residual.add((n, m, b))
    assert {(n, m, b) for n, m, b in residual if m > 2} == {
        (28, 3, 3), (28, 3, 4), (28, 3, 5), (29, 3, 4), (29, 3, 5)}
    constant, fees = exterior_fees([1, 2, 0], {0}, [0]*3, [7, 6, 6])
    assert constant == 18
    assert fees[0, 0].tolist() == [0, 0, 0, 7, 7, 7]
    assert fees[1, 0].tolist() == [7, 7, 7, 0, 0, 0]
    current = representatives(banks[10][:, 0])
    local = SmallExterior()
    for i in (1, 2):
        letters = local.matrices(0, tuple(fees[0, i]), tuple(fees[1, i]))
        current = representatives(products(current, letters))
    assert constant+closed(np.stack(current)) == 56


class WideWitness:
    def __init__(self, width, prices, encoded, distances):
        self.width = width
        k = width-3
        self.charges = 3*prices-3*k-np.array([e*(k-e) for e in range(k+1)])[None, :, None, None]
        self.shapes = tuple(combinations(range(width), 3))
        self.blank_orders = tuple(permutations(range(k)))
        self.encoded = np.loadtxt(encoded, dtype=int)[:, 4:].reshape(prices.shape)
        self.witness = self
        self.distances = Path(distances).read_bytes()

    def extra(self, length, e):
        return EXTRA[self.width][min(length, 6)-2][min(e, self.width-3-e)]

    def __getitem__(self, key):
        shape, e, first, last = key
        code = int(self.encoded[key])
        row, slots = divmod(code, 36)
        f, b = divmod(slots, 6)
        marks = self.shapes[shape]
        fixed = tuple(i for i in range(self.width) if i not in marks)
        order = tuple(fixed[i] for i in self.blank_orders[row])
        def layout(s, slot):
            groups = tuple(marks[i] for i in ORDERS[s]), order[:e], order[e:]
            return tuple(groups[i] for i in ORDERS[slot] if groups[i])
        return layout(first, f), layout(last, b), order[:e]

    def distance(self, p):
        rank = 0
        rest = (1<<self.width)-1
        for j, x in enumerate(p):
            rank = rank*(self.width-j)+(rest&((1<<x)-1)).bit_count()
            rest ^= 1<<x
        return self.distances[rank]

    def prepare(self, p):
        reverse = []
        while self.distance(p):
            old = self.distance(p)
            for i, direction in product(range(self.width-3), (1, 3)):
                q = p[:i]+p[i+direction:i+4]+p[i:i+direction]+p[i+4:]
                if self.distance(q) == old-1:
                    reverse.append((i+1)*(1 if direction == 1 else -1))
                    p = q
                    break
            else:
                raise AssertionError('Missing descent in the exact line table')
        return undo(reverse)


def replay(banks, ordinary, paths):
    from verify_unbuffered_triple_cycles import build
    charges = 3*banks[9]-18-np.array([e*(6-e) for e in range(7)])[None, :, None, None]
    joint = adjacent_pairs(ordinary.census())
    paired = [guarded_pairs(), guarded_pairs(True)]
    rng = Random(81239)
    words = turns = cores = wide_pairs = 0
    for w in (10, 11):
        wide = WideWitness(w, banks[w], *paths[2*(w-10):2*(w-9)])
        for case in range(24):
            length = rng.randrange(3, 8)
            m = length+2*rng.randrange(1, 4)
            g = list(range(m))
            shapes = [rng.randrange(84) for _ in g]
            shapes[0] = rng.randrange(len(wide.shapes))
            twists = [rng.randrange(6) for _ in g]
            if case % 2:
                row = rng.sample(range(1, m), length)
            else:
                row = [0]+rng.sample(range(1, m), length-1)
            for a, b in zip(row, row[1:]+row[:1]):
                g[a] = b
            rest = sorted(set(range(m))-set(row))
            for a, b in zip(rest[::2], rest[1::2]):
                g[a], g[b] = b, a
                if a:
                    shapes[a], shapes[b], twists[a], twists[b] = rng.choice(sorted(HARD))
            gaps = [rng.randrange(3) for _ in g]
            n = 9*m+w-9+3*sum(gaps)
            p = sum(i < v for i, v in enumerate(g))
            offsets = {3*p, 3*p+1, n-3*(m-p), n//2-1, n//2, n//2+1}
            for b in sorted(offsets):
                count, core = build(ordinary, charges, joint, paired, g, shapes, twists, b, gaps, 3, wide)
                turns += count
                cores += core
                words += 1
                wide_pairs += 0 not in row
    assert cores and wide_pairs
    print(f'{words} wider-bin sorting words, {turns} turns, {cores} with a base, {wide_pairs} with a wider two-cycle')


def main(paths):
    if len(paths) not in (3, 7):
        raise SystemExit('Pass tables 9, 10, 11 and optionally the witness and line files for widths 10 and 11.')
    banks = {w: table(w, Path(path)) for w, path in zip((9, 10, 11), paths[:3])}
    ordinary = ExchangePrices()
    assert np.array_equal(banks[9], ordinary.prices)
    for k, expect in ((6, (0, 5, 4, 3, 4, 5, 0)), (7, (0, 2, 4, 4, 4, 4, 2, 0)),
                      (8, (0, 5, 4, 5, 6, 5, 4, 5, 0))):
        assert tuple(cost(e, k-e) for e in range(k+1)) == expect
    verify_cycle_prices(banks)
    verify_quotas()
    verify_exteriors(banks)
    print('All price matrices, the length-14 recurrence, and the exterior checks passed.')
    if len(paths) == 7:
        replay(banks, ordinary, paths[3:])


if __name__ == '__main__':
    main(sys.argv[1:])
