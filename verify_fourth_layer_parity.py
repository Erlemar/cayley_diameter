"""Verify exact distances through relative defect four at widths 1 and 2 modulo three."""

from collections import Counter, defaultdict
from functools import cache
from gzip import open as open_gzip
from itertools import permutations, product
from math import comb
from pathlib import Path
from random import Random

from verify_defect_profile import key, minimum_layouts, origin_changes
from verify_growth_bound import ordinals, signature
from verify_small_support_geodesics import deficit, grow_to, physical_check, shape, shortest
from wrapped4_general import minimum_lift, outgoing_counts, undo
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_single_site import turn
from wrapped4_prescribed_turns import reflect


@cache
def word_index():
    index = defaultdict(list)
    with open_gzip(Path(__file__).with_name('fourth_layer_parity_words.txt.gz'), 'rt') as stream:
        for row in stream:
            s, b, encoded, *raw = row.split()
            n, b = int(s), int(b)
            relative = tuple(int(v, 36) for v in encoded)
            order, gaps = signature(relative)
            index[order, tuple(g%3 for g in gaps)].append(
                (gaps, n-b, b, relative, tuple(map(int, raw))))
    return index


def fourth_defect_word(board, width):
    """Construct an optimal physical word at defect four and interior product 2 modulo 3."""
    n = len(board)
    if sorted(board) != list(range(n)) or min(width, n-width) < 7 or width*(n-width)%3 != 2:
        raise ValueError("Expected a permutation with both widths at least seven and product 2 modulo 3.")
    order, gaps = shape(board, width)
    if deficit(order) != 4:
        raise ValueError("Expected relative defect four.")
    if len(order) <= 4:
        return shortest(list(board), width)
    for invert, mirror in product((False, True), repeat=2):
        b = -width % n if invert != mirror else width
        if b % 3 != 1:
            continue
        p = [board.index(i) for i in range(n)] if invert else list(board)
        if mirror:
            p = [-p[-i%n]%n for i in range(n)]
        order, gaps = shape(p, b)
        m = len(order)
        for start in range(m):
            t = tuple((order[(i+start)%m]-start)%m for i in range(m))
            g = gaps[start:]+gaps[:start]
            for seed in word_index().get((t, tuple(v%3 for v in g)), ()):
                base, a0, b0, _, _ = seed
                if b0 > b or a0 > n-b or any(u > v for u, v in zip(base, g)):
                    continue
                word = grow_to(p, b, g, seed)
                if mirror:
                    word = [reflect(z, n) for z in word]
                return undo(word) if invert else word
    raise AssertionError("The finite coverage is incomplete.")


def minimal_cases():
    cases = set()
    for m in range(5, 9):
        for order, q in ordinals(m):
            if q != 4 or origin_changes(order)[0] != order:
                continue
            for residues in product(range(3), repeat=m):
                reduced = m+sum(residues)
                if reduced % 3 or key(order, residues) != (order, residues):
                    continue
                size = max(15, reduced)
                for gaps in minimum_layouts(residues, size):
                    normalized = key(order, gaps)
                    for width in range(7, size-7, 3):
                        cases.add((size, width, *normalized))
    return cases


def relative_board(order, gaps):
    sites = [0]
    for gap in gaps[:-1]:
        sites.append(sites[-1]+gap+1)
    board = list(range(len(order)+sum(gaps)))
    for i, j in enumerate(order):
        board[sites[i]] = sites[j]
    return tuple(board)


def check_enlargement(relative, width, word, rng):
    n = len(relative)
    board = [(v+width)%n for v in relative]
    gaps = supported_gaps(board, width, word)
    packets = []
    for _ in range(rng.randrange(1, 5)):
        right, left = rng.choice(gaps)
        packets.extend(((rng.choice(right), 1), (rng.choice(left), -1)))
    if rng.randrange(2):
        packets.append(packets[-1])
    grown = inflated_permutation(board, width, packets)
    size = len(grown)
    b = width+3*sum(sign < 0 for _, sign in packets)
    letters = inflate_word(n, width, word, packets)
    adjacent = sum(outgoing_counts(minimum_lift(grown)))
    assert adjacent == b*(size-b)-4 and 3*len(letters) == adjacent+2
    for move in letters:
        turn(grown, abs(move)-1, 4, 1 if move > 0 else -1)
    assert grown == list(range(size))
    return len(letters)


def nine_site_boundary():
    example = (0, 4, 5, 6, 7, 8, 3, 2, 1)
    identity = tuple(range(9))
    assert sum(outgoing_counts(minimum_lift(example))) == 16
    def radius_three(start):
        seen, layer = {start}, {start}
        for _ in range(3):
            following = set()
            for p in layer:
                for i in range(9):
                    for direction in (-1, 1):
                        board = list(p)
                        turn(board, i, 4, direction)
                        following.add(tuple(board))
            layer = following-seen
            seen.update(layer)
        return seen
    first, second = radius_three(identity), radius_three(example)
    assert len(first) == len(second) == 3709 and first.isdisjoint(second)
    board = list(example)
    for g in (-1, -6, -3, 9, -5, 4, -6, -5):
        turn(board, abs(g)-1, 4, 1 if g > 0 else -1)
    assert tuple(board) == identity


def check_two_turn_neighborhood():
    ranks = [p for p in permutations(range(8))
             if all(p[i] != i and p[p[i]] == i for i in range(8)) and deficit(p) == 4]
    assert len(ranks) == 14
    rng = Random(636)
    trials = turns = 0
    for n in (21, 27, 33, 39, 51, 75):
        top = n*n//4
        for count in (1, 2):
            for order in ranks:
                starts = [rng.randrange(n)]
                occupied = {(starts[0]+j)%n for j in range(4)}
                if count == 2:
                    starts.append(rng.choice([i for i in range(n)
                                              if all((i+j)%n not in occupied for j in range(4))]))
                    occupied.update((starts[1]+j)%n for j in range(4))
                sites = sorted(rng.sample([i for i in range(n) if i not in occupied], 8))
                b = rng.choice((n//2, n-n//2))
                base = [(i+b)%n for i in range(n)]
                for i, j in enumerate(order):
                    base[sites[i]] = (sites[j]+b)%n
                solution = fourth_defect_word(base, b)
                board = base.copy()
                prefix = [rng.choice((-1, 1))*(i+1) for i in starts]
                for g in prefix:
                    turn(board, abs(g)-1, 4, 1 if g > 0 else -1)
                assert sum(outgoing_counts(minimum_lift(board))) == top-4-3*count
                word = list(undo(prefix))+list(solution)
                assert len(word) == (top+4)//3-2+count
                for g in word:
                    turn(board, abs(g)-1, 4, 1 if g > 0 else -1)
                assert board == list(range(n))
                trials += 1
                turns += len(word)
    assert 28*21*(21-7)*comb(21-8, 8) == 10594584
    return trials, turns


def verify():
    nine_site_boundary()
    required = minimal_cases()
    by_size = Counter()
    turns = expanded = expanded_turns = 0
    rng = Random(635)
    with open_gzip(Path(__file__).with_name('fourth_layer_parity_words.txt.gz'), 'rt') as stream:
        for i, line in enumerate(stream):
            s, b, encoded, *raw = line.split()
            n, width = int(s), int(b)
            relative = tuple(int(v, 36) for v in encoded)
            assert len(relative) == n and sorted(relative) == list(range(n))
            order, gaps = signature(relative)
            assert deficit(order) == 4 and relative == relative_board(order, gaps)
            required.remove((n, width, order, gaps))
            word = tuple(map(int, raw))
            assert 3*len(word) == width*(n-width)-2
            physical_check(n, width, relative, word)
            by_size[n, width] += 1
            turns += len(word)
            if i % 97 == 0 or n == 24:
                expanded_turns += check_enlargement(relative, width, word, rng)
                expanded += 1
    assert not required
    print('Certified centered and unbalanced words', sum(by_size.values()),
          'turns', turns, 'by size and width', sorted(by_size.items()))
    print('Expanded labeled words', expanded, 'turns', expanded_turns)
    print('Deeper-layer word replays and turns', check_two_turn_neighborhood())


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
