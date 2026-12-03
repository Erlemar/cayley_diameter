"""Verify the single adjacent bin exchange at every whole-bin offset."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from wrapped4_bin_offsets import rooted
from wrapped4_growth import cut_bounds, envelope
from wrapped4_intervals import check, insert_physical
from wrapped4_triple_tiles import UNITS, parity


DATA = Path(__file__).with_name('adjacent_twisted_bin_words.txt.gz')
CHECKSUM = 'f2db0504d8ed00c8f47851d8e088a5b51c140c88f3df8cb14053ae381038f03f'


def swapped(shape, start):
    dest = list(range(len(shape)))
    dest[start], dest[start+1] = dest[start+1], dest[start]
    return tuple(3*dest[i]+j for i, code in enumerate(shape) for j in UNITS[code])


def read_words():
    assert sha256(DATA.read_bytes()).hexdigest() == CHECKSUM
    prices, seeds = {}, {}
    turns = Counter()
    with gzip.open(DATA, 'rt', encoding='ascii') as source:
        for row in source:
            kind, a, b, symbols, split, *letters = row.split()
            a, b, split = int(a), int(b), int(split)
            shape = tuple(map(int, symbols))
            word = tuple(map(int, letters))
            if kind == 'tile':
                k = len(shape)
                assert 2 <= k <= 4 and 0 <= a < k-1 and 0 <= b <= k
                assert 0 <= split <= len(word)
                check((swapped(shape, a), 3*b, word[:split], word[split:]))
                key = a, b, shape
                assert key not in prices
                prices[key] = len(word)
            else:
                assert kind == 'seed' and len(shape) == 6
                key = a, b, shape
                assert key not in seeds and 0 <= split <= 6
                sig = swapped(shape, 2)
                assert all(1 <= abs(m) <= 18 for m in word)
                replay([(x+3*split) % 18 for x in sig], word)
                low, high = cut_bounds(envelope(18, word), 0)
                assert 3*split-18 <= low <= high <= 3*split
                seeds[key] = split, word
            turns[kind] += len(word)
    assert len(prices) == sum((k-1)*(k+1)*6**k for k in (2, 3, 4))
    print('Checked local words', len(prices), 'turns', turns['tile'])
    return prices, seeds


def outside_charge(h, width, remaining_parity):
    # At the even center the four-divisible circle is covered by (173).
    # In the other residue the complement of 2 or 6 bins is a complete 12-site grid.
    if h == 0 and width % 4 == 2:
        return remaining_parity
    return 2-remaining_parity


def verify_contexts(prices, seeds):
    @cache
    def local(h, total, a, u):
        k = len(u)
        exterior = outside_charge(h, k, total ^ parity(u))
        return min((prices[a, e, u]-3*e*(k-e)+exterior
                    for e in range(k+1) if abs(h-k+2*e) <= 1), default=100)

    @cache
    def short_fits(h, total, a, u):
        return local(h, total, a, u) <= 3*(h*h//4)+1+h%2

    rng = Random(1478)
    used = set()
    short_counts = Counter()
    lengths = Counter()
    enlarged_turns = 0
    windows = [(i, j) for i in range(3) for j in range(4, 7) if j-i <= 4]
    for shape in product(range(6), repeat=6):
        for h in range(5):
            for total in (0, 1):
                if any(short_fits(h, total, 2-i, shape[i:j]) for i, j in windows):
                    short_counts[h] += 1
                    continue
                key = h, total, shape
                e, word = seeds[key]
                used.add(key)
                lengths[h, len(word)] += 1
                imbalance = h-6+2*e
                assert abs(imbalance) <= 1
                remaining_parity = total ^ parity(shape)
                charge = len(word)-3*e*(6-e)+outside_charge(h, 6, remaining_parity)
                assert charge <= 3*(h*h//4)+1+h%2

                # Insert a genuine twisted exterior of the required sign and quota.
                size = 4+h%2
                outside = tuple(rng.randrange(6) for _ in range(size-1))
                outside += (rng.choice([v for v in range(6)
                                        if parity(outside+(v,)) == remaining_parity]),)
                q = (size-imbalance)//2
                tile = rooted(outside, q)
                sig = swapped(shape, 2)
                source, enlarged = insert_physical(sig, 3*e, word, 0, tile)
                n = 18+3*size
                relative = tuple(tile[0])+tuple(x+3*size for x in sig)
                assert tuple(source) == tuple((x+3*(e+q)) % n for x in relative)
                assert len(enlarged) <= (n*n//4+4)//3
                replay(source, enlarged)
                enlarged_turns += len(enlarged)
    assert used == set(seeds)
    assert tuple(short_counts[h] for h in range(5)) == (92818, 93311, 93312, 93312, 93312)
    assert lengths == {(0, 26): 234, (0, 27): 260, (1, 26): 1}
    print('Short-window successes at imbalances 0 through 4', tuple(short_counts[h] for h in range(5)))
    print('Protected seeds', len(used), 'turns', sum(v*n for (_, v), n in lengths.items()),
          'enlarged turns', enlarged_turns)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify_contexts(*read_words())
