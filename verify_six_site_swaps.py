"""Centered rotations of independent six-site blocks with mixed internal signs."""
from functools import cache
from itertools import permutations, product
from pathlib import Path
import random

from wrapped4_intervals import check, common_cut, concatenate, insert
from wrapped4_permuted_blocks import local_six
from wrapped4_triple_tiles import ODD, UNITS, few_odd


SIX = tuple(permutations(range(6)))
SWAPS = frozenset(i for i, p in enumerate(SIX) if sum(v != j for j, v in enumerate(p)) == 2)
SWAPS_WITHOUT_END_EDGES = SWAPS - {SIX.index((1, 0, 2, 3, 4, 5)), SIX.index((0, 1, 2, 3, 5, 4))}


def length(tile):
    return len(tile[2]) + len(tile[3])


def triple_shapes(block):
    p = SIX[block]
    if any(i//3 != v//3 for i, v in enumerate(p)):
        raise ValueError("The block splits a triple.")
    return tuple(UNITS.index(tuple(p[i+j]-i for j in range(3))) for i in (0, 3))


@cache
def pairs():
    result = {}
    with Path(__file__).with_name("six_site_swap_pairs.txt").open() as stream:
        for row in stream:
            a, b, split, *word = map(int, row.split())
            assert a in SWAPS and b in SWAPS and 0 <= split <= len(word) <= 12
            sigma = SIX[a] + tuple(6+i for i in SIX[b])
            tile = sigma, 6, tuple(word[:split]), tuple(word[split:])
            check(tile)
            assert common_cut(tile, 6) and (a, b) not in result
            result[a, b] = tile
    return result


def centered_certificate(blocks):
    """Return a two-part word for either class on the six-site block page."""
    blocks = tuple(blocks)
    if not blocks or any(b < 0 or b >= len(SIX) for b in blocks):
        raise ValueError("Expected a nonempty sequence of six-site permutation ranks.")
    local = local_six()
    marked = [i for i, b in enumerate(blocks) if b in SWAPS]
    for b in blocks:
        if b not in SWAPS and (length(local[SIX[b]]) not in (1, 3)):
            raise ValueError("An even block exceeds its three-move allowance.")
    pieces = []
    cursor = 0
    for first, last in zip(marked[::2], marked[1::2]):
        pieces.extend(local[SIX[b]] for b in blocks[cursor:first])
        pair = pairs().get((blocks[first], blocks[last]))
        if pair is None:
            shape = tuple(s for b in blocks[first:last+1] for s in triple_shapes(b))
            if sum(s in ODD for s in shape) > 2:
                raise ValueError("This interval needs a separate centered certificate.")
            pair = few_odd(shape, len(shape)//2)
        elif last > first+1:
            inner = concatenate(local[SIX[b]] for b in blocks[first+1:last])
            pair = insert(pair, 6, inner)
        pieces.append(pair)
        cursor = last+1
    pieces.extend(local[SIX[b]] for b in blocks[cursor:])
    return concatenate(pieces)


def verify():
    local = local_six()
    for tile in local.values():
        check(tile)
    assert len(SWAPS) == 15 and all(length(local[SIX[b]]) <= 4 for b in SWAPS)
    even = [i for i, p in enumerate(SIX) if length(local[p]) in (1, 3)]
    assert len(even) == 306
    triple_even = [i for i, p in enumerate(SIX)
                   if all(j//3 == v//3 for j, v in enumerate(p))
                   and all(s not in ODD for s in triple_shapes(i))]
    assert len(triple_even) == 9 and set(triple_even) <= set(even)
    missing = set(product(SWAPS, repeat=2)) - pairs().keys()
    assert len(missing) == 4 and not missing.intersection(product(SWAPS_WITHOUT_END_EDGES, repeat=2))
    for a, b in missing:
        assert sum(s in ODD for s in triple_shapes(a)+triple_shapes(b)) == 2
    rng = random.Random(49237)
    cases = [[a, *rng.choices(triple_even, k=gap), b] for a, b in sorted(missing)
             for gap in range(9)]
    for allowed in (sorted(set(even) | SWAPS_WITHOUT_END_EDGES), sorted(set(triple_even) | SWAPS)):
        for size in range(2, 20):
            seq = rng.choices(allowed, k=size)
            for i in range(0, size, 3):
                seq[i] = rng.choice(sorted(SWAPS_WITHOUT_END_EDGES))
            cases.append(seq)
    for blocks in cases:
        tile = centered_certificate(blocks)
        expected = tuple(6*j+v for j, b in enumerate(blocks) for v in SIX[b])
        assert tile[0] == expected and tile[1] == 3*len(blocks)
        assert length(tile) <= 3*len(blocks)**2 + sum(b in SWAPS for b in blocks)%2
        check(tile)
    print(f"Replayed {len(pairs())} protected pairs, all 720 single blocks, and {len(cases)} full constructions.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use normal Python so that verification assertions run.")
    verify()
