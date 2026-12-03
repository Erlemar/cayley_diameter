"""Check the even half-turn when exactly three bins lie on one arc between the exchanged bins."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import check_word, interval_word
from wrapped4_intervals import insert_physical
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('short_arc_twisted_bin_words.txt.gz')


def verify():
    assert sha256(DATA.read_bytes()).hexdigest() == '22a864c650985efb03f0867041a570797e812fb9c601ba9f4c870d61fc851900'
    core, sides, grid = {}, {}, {}
    turns = Counter()
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for row in file:
            kind, start, e, symbols, *letters = row.split()
            start, e, s = int(start), int(e), tuple(map(int, symbols))
            k = len(s)
            assert all(0 <= x < 6 for x in s) and 0 <= start < k-4
            v = list(range(k))
            v[start], v[start+4] = v[start+4], v[start]
            word = tuple(map(int, letters))
            relative = order(v, s)
            check_word(relative, e, (0,), word)
            turns[kind] += len(word)
            if kind == 'core':
                assert k == 5 and e in (2, 3) and s not in core
                core[s] = len(word)-18
            elif kind == 'side':
                assert k == 6 and e == 3 and (start, s) not in sides
                # Only even original exteriors survive the first step.
                p = parity(s[:start]+s[start+5:])
                assert len(word)-27+2-p <= 1
                sides[start, s] = word
            else:
                assert kind == 'grid' and (k, start, e) in ((6, 0, 3), (8, 1, 4))
                assert s not in grid
                p = parity(s[:start]+s[start+5:])
                assert len(word)-3*e*(k-e)+p <= 1
                grid[s] = (relative, e, word, p)

    assert len(core) == 6**5
    histogram = Counter(c+18 for c in core.values())
    assert histogram == {15: 2410, 16: 3827, 17: 1478, 18: 61}
    used_sides, used_grid = set(), set()
    difficult = 0
    for s in product(range(6), repeat=5):
        for outside_sign in (0, 1):
            if core[s]+2-outside_sign <= 1:
                continue
            assert outside_sign == 0
            for x, y in product(range(6), repeat=2):
                options = {(1, (x,)+s), (0, s+(y,))} & sides.keys()
                if options:
                    used_sides.update(options)
                    continue
                difficult += 1
                # Only the right donor is needed when the original gap is 1 mod 4.
                # In the other residue retain one left and two consecutive right donors.
                used_grid.add(s+(y,))
                used_grid.update((x,)+s+(y, z) for z in range(6))
    assert difficult == 13 and used_sides == sides.keys() and used_grid == grid.keys()
    assert len(sides) == 706 and len(grid) == 91 and sum(turns.values()) == 145674
    rng = Random(769)
    extra_turns = 0
    for s, (relative, e, word, p) in sorted(grid.items()):
        length = 4 if len(s) == 6 else 8
        outside = [rng.choice((0, 3, 4)) for _ in range(length)]
        if p:
            outside[rng.randrange(length)] = rng.choice((1, 2, 5))
        tile = interval_word(tuple(outside), 0)
        board, larger = insert_physical(relative, 3*e, word, 0, tile)
        n = len(board)
        expected = tuple(tile[0])+tuple(z+3*length for z in relative)
        assert board == [(z+n//2) % n for z in expected]
        assert len(larger) <= (n*n//4+4)//3
        replay(board, larger)
        extra_turns += len(larger)
    print('Five-bin lengths', dict(sorted(histogram.items())), 'unresolved two-donor contexts', difficult)
    print('Physical words', len(core)+len(sides)+len(grid), 'turns', dict(turns),
          'enlarged words', len(grid), 'turns', extra_turns)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
