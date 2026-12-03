"""Verify the sharp odd-size bound for four neighboring permuted triple bins."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path

from verify_adjacent_twisted_bins import read_words
from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import COARSE, BASE, load_words, order
from wrapped4_bin_offsets import rooted
from wrapped4_growth import cut_bounds, envelope
from wrapped4_intervals import insert_physical
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('four_local_odd_maximum_words.txt.gz')
CHECKSUM = 'e0e1aa221bd7f809e3216e2603715783e395470f12baff775e6eff8028259708'
FIVE = tuple(permutations(range(5)))


def sign(v):
    return sum(x > y for i, x in enumerate(v) for y in v[i+1:]) % 2


def five_representative(v):
    inverse = tuple(v.index(i) for i in range(5))
    return min(tuple(s*(w[(a+s*i) % 5]-a) % 5 for i in range(5))
               for w in (v, inverse) for a in range(5) for s in (1, -1))


def read_certificates():
    assert sha256(DATA.read_bytes()).hexdigest() == CHECKSUM
    small, sides, grids = set(), set(), set()
    counts, turns = Counter(), Counter()
    enlarged_turns = 0
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for row in file:
            kind, index, *fields = row.split()
            j = int(index)
            counts[kind] += 1
            if kind == 'small':
                code, *letters = map(int, fields)
                key = j, code
                assert key not in small and 0 <= code < 6**5 and 0 <= j < len(FIVE)
                shape = tuple(code//6**i % 6 for i in range(5))
                assert parity(shape) == sign(FIVE[j]) and len(letters) <= 18
                replay(order(FIVE[j], shape), letters)
                small.add(key)
                turns[kind] += len(letters)
                continue

            assert 1 <= j < len(COARSE)
            v = COARSE[j]
            if kind == 'side':
                side, symbols, *letters = fields
                u = tuple(map(int, symbols))  # Four core orders, then the donor.
                key = j, side, u
                assert side in ('l', 'r') and len(u) == 5 and key not in sides
                sides.add(key)
                shape = u if side == 'r' else u[-1:]+u[:-1]
                local = v+(4,) if side == 'r' else (0, *(1+x for x in v))
            else:
                assert kind == 'grid'
                symbols, *letters = fields
                shape = tuple(map(int, symbols))
                key = j, shape
                assert len(shape) in (5, 7) and key not in grids
                grids.add(key)
                local = v+(4,) if len(shape) == 5 else (0, *(1+x for x in v), 5, 6)
            assert all(0 <= u < 6 for u in shape)
            word = tuple(map(int, letters))
            k = len(shape)
            e = k//2
            n = 3*k
            external_sign = sign(v) ^ parity(shape)  # The complete board is even.
            exterior_charge = 2-external_sign if kind == 'side' else external_sign
            assert len(word)-3*e*(k-e)+exterior_charge <= 1
            relative = order(local, shape)
            replay([(p+3*e) % n for p in relative], word)
            low, high = cut_bounds(envelope(n, word), 0)
            assert 3*e-n <= low <= high <= 3*e
            turns[kind] += len(word)
            if kind == 'grid':
                outside = rooted((2*external_sign, 0, 0, 0), 2)
                board, enlarged = insert_physical(relative, 3*e, word, 0, outside)
                full = tuple(outside[0])+tuple(p+12 for p in relative)
                size = len(board)
                assert tuple(board) == tuple((p+3*(e+2)) % size for p in full)
                bins = size//3
                assert len(enlarged) <= 3*(bins*bins//4)
                replay(board, enlarged)
                enlarged_turns += len(enlarged)

    representatives = {i for i, v in enumerate(FIVE) if five_representative(v) == v}
    expected = {(j, sum(u*6**i for i, u in enumerate(shape))) for j in representatives
                for shape in product(range(6), repeat=5) if parity(shape) == sign(FIVE[j])}
    assert len(representatives) == 17 and small == expected
    assert counts == {'small': 66096, 'side': 7930, 'grid': 1375}
    assert turns == {'small': 1177456, 'side': 130988, 'grid': 46267}
    print('Five-bin coarse orbits', len(representatives), 'even labeled words', len(small),
          'turns', turns['small'], flush=True)
    print('Protected words', len(sides), len(grids), 'turns', turns['side'], turns['grid'],
          'additional enlarged turns', enlarged_turns, flush=True)
    return sides, grids


def verify():
    sides, grids = read_certificates()
    costs, _ = load_words()
    adjacent, _ = read_words()
    for j in sorted(BASE-{0}):
        start = next(i for i, dest in enumerate(COARSE[j]) if i != dest)
        for u in product(range(6), repeat=4):
            for e in (1, 2):
                costs[j, e, u] = adjacent[start, e, u]-3*e*(4-e)

    seen_sides, needed_grids = set(), set()
    cases = Counter()
    for j, v in enumerate(COARSE[1:], start=1):
        for core in product(range(6), repeat=4):
            p = sign(v) ^ parity(core)
            c1, c2 = (costs[j, e, core] for e in (1, 2))
            assert min(c1+2-p, c2+8-p) <= 7  # Seven bins at imbalance three.
            assert min(c1+p, c2+8-p) <= 7    # Nine bins at imbalance three.
            if min(c1, c2)+2-p <= 1:
                cases['four'] += 36
                continue
            for x, y in product(range(6), repeat=2):
                options = {(j, 'l', core+(x,)), (j, 'r', core+(y,))} & sides
                if options:
                    seen_sides.update(options)
                    cases['five'] += 1
                    continue
                cases['grid'] += 1
                needed_grids.add((j, core+(y,)))
                needed_grids.update((j, (x,)+core+(y, z)) for z in range(6))
    assert seen_sides == sides and needed_grids == grids
    assert cases['grid'] == 205 and sum(cases.values()) == 23*6**6
    print('Even-board six-bin contexts at imbalance one', dict(cases), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
