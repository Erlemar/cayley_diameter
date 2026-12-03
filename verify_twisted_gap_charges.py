"""Check the gap charges for arbitrarily separated exchanged triples."""
from functools import cache
from itertools import product
from random import Random

from agy_branch.verify_eleven_twisted_triples import verify_step1_algebra_and_burnside
from verify_five_run_steps import replay
from wrapped4_bin_offsets import rooted, short
from wrapped4_intervals import check, concatenate, insert, physical_word
from wrapped4_triple_tiles import UNITS, parity


def base(width, imbalance, sign):
    if imbalance == width % 2:
        return sign if 4 <= width <= 7 else 2-sign
    return {(2, 2): 6, (3, 3): 8, (4, 2): 4}[width, imbalance]-sign


@cache
def plans(width, imbalance, sign):
    if imbalance == width % 2:
        pieces = [((width, imbalance),)]
    elif imbalance == 2:
        if width in (2, 4):
            pieces = [((width, 2),)]
        elif width == 6:
            pieces = [((3, 1), (3, 1))]
        else:
            pieces = [((5, 1), (width-5, 1))]
    elif imbalance == 3:
        if width == 3:
            pieces = [((3, 3),)]
        elif width == 5:
            pieces = [((2, 2), (3, 1))]
        else:
            pieces = [((4, 2), (width-4, 1))]
            if width == 11:
                pieces.append(((3, 1), (3, 1), (5, 1)))
            if width >= 13:
                pieces.append(((5, 1), (5, 1), (width-10, 1)))
    else:
        raise ValueError('Unsupported imbalance.')
    def maximum(parts):
        assert sum(w for w, _ in parts) == width and sum(d for _, d in parts) == imbalance
        return max(sum(base(w, d, p) for (w, d), p in zip(parts, flags))
                   for flags in product((0, 1), repeat=len(parts)) if sum(flags) % 2 == sign)
    return min((maximum(parts), parts) for parts in pieces)


def choose(a, b, h, pa, pb):
    options = []
    for j in range(a % 2, min(a, h, 3)+1, 2):
        if not 0 <= h-j <= min(b, 3) or (b-h+j) % 2:
            continue
        ca, left = plans(a, j, pa)
        cb, right = plans(b, h-j, pb)
        options.append((ca+cb, left, right))
    return min(options)


def make_gap(shape, parts):
    tiles = []
    start = 0
    for width, d in parts:
        part = shape[start:start+width]
        e = (width-d)//2
        if d == width % 2:
            tile = rooted(part, e)
        else:
            tile = short(part, e)
        tiles.append(tile)
        start += width
    assert start == len(shape)
    return concatenate(tiles)


def verify():
    cases = 0
    for a, b in product(range(3, 101), repeat=2):
        h = 4 if (a+b) % 2 == 0 else 3
        if h == 3 and sorted((a, b)) in ([3, 4], [3, 6]):
            continue
        for pa, pb in product((0, 1), repeat=2):
            cost, _, _ = choose(a, b, h, pa, pb)
            assert 3+cost <= 3*(h*h//4)+1+h%2, (a, b, h, pa, pb, cost)
            cases += 1
    rng = Random(761)
    _, _, host = verify_step1_algebra_and_burnside()
    words = turns = 0
    for _ in range(160):
        a, b = rng.randrange(3, 23), rng.randrange(3, 23)
        m = a+b+2
        h = 4-m%2
        if h == 3 and sorted((a, b)) in ([3, 4], [3, 6]):
            continue
        shape = tuple(rng.randrange(6) for _ in range(m))
        left, right = shape[1:a+1], shape[a+2:]
        _, lp, rp = choose(a, b, h, parity(left), parity(right))
        middle = insert(host[1, 1, shape[0], shape[a+1]], 3, make_gap(left, lp))
        tile = concatenate([middle, make_gap(right, rp)])
        dest = list(range(m))
        dest[0], dest[a+1] = dest[a+1], dest[0]
        relative = tuple(3*dest[i]+v for i, x in enumerate(shape) for v in UNITS[x])
        assert tuple(tile[0]) == relative and tile[1] == 3*((m-h)//2)
        check(tile)
        word = physical_word(tile)
        assert len(word) <= ((3*m)**2//4+4)//3
        replay([(x+tile[1]) % (3*m) for x in relative], word)
        words += 1
        turns += len(word)
    print('Separated gap and sign cases', cases, 'physical words', words, 'turns', turns)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
