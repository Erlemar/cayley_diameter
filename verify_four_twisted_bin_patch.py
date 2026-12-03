"""Certify an arbitrary permutation of four neighboring triple bins at every bin shift."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from wrapped4_bin_offsets import rooted
from wrapped4_growth import cut_bounds, envelope
from wrapped4_intervals import check, concatenate, insert_physical
from wrapped4_triple_tiles import UNITS, parity


COARSE = tuple(permutations(range(4)))
BASE = {0, 1, 2, 6}  # Identity, or just one adjacent exchange.
DATA = Path(__file__).with_name('four_twisted_bin_patch_words.txt.gz')


def order(v, shape):
    return tuple(3*block+j for block, s in zip(v, shape) for j in UNITS[s])


def load_words():
    assert sha256(DATA.read_bytes()).hexdigest() == 'ac140c136a72fe6f9d25f13fb4619108c10ba788a74714467aa4f405172a2e00'
    costs, seeds = {}, {}
    local_turns = 0
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for row in file:
            kind, index, *fields = row.split()
            index = int(index)
            assert index in range(24) and index not in BASE
            if kind == 'local':
                e, symbols, front, *letters = fields
                shape = tuple(map(int, symbols))
                word = tuple(map(int, letters))
                e, front = int(e), int(front)
                assert e in (1, 2) and len(shape) == 4 and 0 <= front <= len(word)
                check((order(COARSE[index], shape), 3*e, word[:front], word[front:]))
                key = index, e, shape
                assert key not in costs
                costs[key] = len(word)-3*e*(4-e)
                local_turns += len(word)
            else:
                assert kind == 'seed'
                symbols, *letters = fields
                shape = tuple(map(int, symbols))
                key = index, shape
                assert len(shape) == 6 and key not in seeds
                word = tuple(map(int, letters))
                assert all(1 <= abs(m) <= 18 for m in word)
                v = (0, *(1+j for j in COARSE[index]), 5)
                replay([(x+9) % 18 for x in order(v, shape)], word)
                low, high = cut_bounds(envelope(18, word), 0)
                assert -9 <= low <= high <= 9
                seeds[key] = word
    assert len(costs) == 20*2*6**4 and local_turns == 489828
    return costs, seeds


def verify():
    costs, seeds = load_words()
    used = set()
    counts = Counter()
    turns = 0
    rng = Random(762)
    for index, v in enumerate(COARSE):
        if index in BASE:
            assert sum(i != j for i, j in enumerate(v)) in (0, 2)
            assert all(abs(i-j) <= 1 for i, j in enumerate(v))
            continue
        extended = (0, *(x+1 for x in v), 5)
        for core in product(range(6), repeat=4):
            center = costs[index, 2, core]
            quarter = costs[index, 1, core]
            for outside_sign in (0, 1):
                # On 30 sites the six ordinary bins can take imbalance two,
                # or the four-bin core can take the entire imbalance instead.
                assert min(center+4-outside_sign, quarter+2-outside_sign) <= 4
                if center+2-outside_sign <= 1:
                    counts['short'] += 36
                    continue
                for x, y in product(range(6), repeat=2):
                    shape = (x,)+core+(y,)
                    key = index, shape
                    word = seeds[key]
                    tail = outside_sign ^ parity((x, y))
                    assert len(word)-27+tail <= 1
                    counts['physical'] += 1
                    if key in used:
                        continue
                    used.add(key)
                    # Alternate one and two ordinary 12-site intervals.
                    # At most one is odd, so their centered charges add to tail.
                    grid = []
                    for part in range(1+len(used)%2):
                        prefix = tuple(rng.randrange(6) for _ in range(3))
                        sign = tail if part == 0 else 0
                        last = rng.choice([z for z in range(6) if parity(prefix+(z,)) == sign])
                        grid.append(rooted(prefix+(last,), 2))
                    outside = concatenate(grid)
                    local = order(extended, shape)
                    source, whole = insert_physical(local, 9, word, 0, outside)
                    n = len(source)
                    relative = tuple(outside[0])+tuple(x+len(outside[0]) for x in local)
                    assert tuple(source) == tuple((x+n//2) % n for x in relative)
                    assert len(whole) <= (n*n//4+4)//3
                    replay(source, whole)
                    turns += len(whole)
    assert len(used) == 12168 and used == set(seeds)
    assert sum(map(len, seeds.values())) == 322202
    assert sum(counts.values()) == 20*2*6**6
    print('20 coarse orders, half-turn contexts', dict(counts))
    print('Short local words', len(costs), 'turns', 489828)
    print('Protected words', len(seeds), 'turns', 322202, 'enlarged turns', turns)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
