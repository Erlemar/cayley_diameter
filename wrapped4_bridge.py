"""Four-cell sorting words for binary affine inversion codes.

A signed move uses a one-based start. Positive rotates four cells left,
negative rotates them right. The returned word sorts the given affine lift.
Run this file directly to check the finite proof and replay complete words.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import random


@dataclass(frozen=True)
class Bridge:
    width: int
    split: int
    moves: tuple
    gaps: tuple
    clean: tuple


def rotate_linear(values, move):
    i = abs(move) - 1
    assert 0 <= i <= len(values) - 4
    a, b, c, d = values[i:i + 4]
    values[i:i + 4] = (b, c, d, a) if move > 0 else (d, a, b, c)


@lru_cache(None)
def bridges(filename="binary_bridge_seeds.json"):
    path = Path(__file__).with_name(filename)
    result = []
    for row in json.loads(path.read_text()):
        n, split, moves = row["width"], row["split"], tuple(row["moves"])
        assert 3 <= n <= 13 and 0 <= split <= len(moves) <= n - 3 + 2
        values = list(range(n))
        clean = set(values[3:])
        for step in range(len(moves) + 1):
            if step == split:
                mid = tuple(values)
            if step < len(moves):
                move = moves[step]
                i = abs(move) - 1
                # A clean positive label never moves right in the path
                # from the left packet to the right packet.
                clean.difference_update(values[i:i + 1] if move > 0 else values[i:i + 3])
                rotate_linear(values, move)
        assert values == list(range(3, n)) + [0, 1, 2]
        a, b, c = (mid.index(z) for z in range(3))
        assert a < b < c
        gaps = a, b - a - 1, c - b - 1, n - 1 - c
        assert min(gaps[0], gaps[3]) == 0
        choices = tuple(next((x for x in group if x in clean), None)
                        for group in (mid[a + 1:b], mid[b + 1:c]))
        result.append(Bridge(n, split, moves, gaps, choices))
    return tuple(result)


def growth(bridge, gaps):
    x, a, b, y = gaps
    u, base_a, base_b, v = bridge.gaps
    if u > x or v > y:
        return None
    deltas = a - base_a, b - base_b
    if any(d < 0 or d % 3 or (d and token is None)
           for d, token in zip(deltas, bridge.clean)):
        return None
    return deltas


def verify_coverage():
    # Above five, a gap is visible only through its residue modulo three.
    table = bridges()
    assert len(table) == 18
    assert all(max(b.gaps[1:3]) <= 5 and max(b.gaps[0], b.gaps[3]) <= 2 for b in table)
    vertices = set(product(range(9), repeat=3))
    edges = {v: [] for v in vertices}
    for x, a, b, y in product(range(9), repeat=4):
        if all(growth(seed, (x, a, b, y)) is None for seed in table):
            edges[x, a, b].append((a, b, y))
    edge_count = sum(map(len, edges.values()))
    rounds = []
    while vertices:
        sinks = {v for v in vertices if not any(w in vertices for w in edges[v])}
        assert sinks, "A directed cycle of uncovered gap configurations remains"
        rounds.append(len(sinks))
        vertices -= sinks
    assert edge_count == 2916 and rounds == [311, 72, 81, 144, 74, 28, 18, 1]
    return edge_count, rounds


def verify_period_bound():
    """Integer part of the proof that a compatible counterexample has n <= 566."""
    zeros = 3
    for _ in range(50):
        zeros += (zeros + 10) // 11
    assert zeros == 606
    largest = 0
    for initial in range(6, 133):
        zeros = initial
        for nonfinal in range(1, 50):
            zeros += (zeros + 10) // 11
            if zeros - initial <= 12 * nonfinal:
                largest = max(largest, 2 * initial + 12 * nonfinal + 2)
    assert largest == 566
    return largest


def expand_bridge(bridge, deltas):
    sizes = [1] * bridge.width
    for label, extra in zip(bridge.clean, deltas):
        if extra:
            sizes[label] += extra
    blocks = list(range(bridge.width))
    before, after = [], []
    for step, move in enumerate(bridge.moves):
        part = before if step < bridge.split else after
        i = abs(move) - 1
        start = sum(sizes[x] for x in blocks[:i])
        window = blocks[i:i + 4]
        if move > 0:
            pivot = sizes[window[0]]
            rest = sum(sizes[x] for x in window[1:])
            # Pass each neighbor triple left across all pivot copies.
            for offset in range(0, rest, 3):
                for j in reversed(range(pivot)):
                    part.append(start + offset + j + 1)
        else:
            pivot = sizes[window[-1]]
            rest = sum(sizes[x] for x in window[:-1])
            for j in range(pivot):
                for offset in reversed(range(0, rest, 3)):
                    part.append(-(start + j + offset + 1))
        rotate_linear(blocks, move)
    assert len(before) + len(after) == len(bridge.moves) + sum(deltas)
    return before, after


def binary_source(positive, height):
    """Literal degree-zero window with the indicated binary outgoing code."""
    n = len(positive)
    zeros = [i for i in range(n) if not positive[i]]
    if not zeros:
        raise ValueError("A nonzero affine code requires a zero.")
    values = [i + height for i in range(n)]
    for j, i in enumerate(zeros):
        period, index = divmod(j - height, len(zeros))
        values[i] = zeros[index] + period * n + height
    return values


def inverse_at(word, anchor, n):
    for move in reversed(word):
        start = (anchor + abs(move) - 1) % n + 1
        yield -start if move > 0 else start


def sorting_word(positive, height):
    """Construct the word for zeros and a common positive multiple of three."""
    n = len(positive)
    zeros = [i for i in range(n) if not positive[i]]
    if n < 5 or len(zeros) < 3 or height <= 0 or height % 3:
        raise ValueError("Need n >= 5, at least three zeros, and height in 3,6,...")
    if len(zeros) == n:
        return []
    g = [(zeros[(i + 1) % len(zeros)] - z - 1) % n for i, z in enumerate(zeros)]
    for i, z in enumerate(zeros):
        gaps = tuple(g[j % len(g)] for j in range(i - 1, i + 3))
        for seed in bridges():
            deltas = growth(seed, gaps)
            if deltas is not None:
                return word_at_bridge(positive, height, z - seed.gaps[0], seed, deltas)
    raise AssertionError("Coverage theorem failed")


def word_at_bridge(positive, height, anchor, seed, deltas):
    return clipped_word([height if active else 0 for active in positive],
                        height, anchor, seed, deltas)


def clipped_word(code, height, anchor, seed, deltas):
    """Sort the factor with code min(code, height) at an eligible bridge."""
    n = len(code)
    width = seed.width + sum(deltas)
    assert width <= n
    left, right = expand_bridge(seed, deltas)
    word = list(inverse_at(left, anchor, n))
    # A full lap sends its coded list three cells forward. During each
    # earlier lap every protected label still has at least three inversions.
    outside = [(j, code[(anchor + j) % n]) for j in range(n - 1, width - 1, -1)]
    for level in range(0, height - 3, 3):
        word.extend((anchor + j) % n + 1 for j, c in outside if c > level)
        word.extend((anchor + j) % n + 1 for j in range(width - 1, 2, -1))
        anchor += 3
    word.extend((anchor + j) % n + 1 for j, c in outside if c >= height)
    word.extend(inverse_at(right, anchor + 3, n))
    return word


def compatible_word(code, templates=None):
    """Sort an affine source with three zeros and three-divisible codes.

    Each stage crosses the largest number of levels supported by one
    certificate. The second result lists (height removed, extra moves).
    """
    if templates is None:
        templates = bridges()
    c = list(code)
    n = len(c)
    if n < 5 or c.count(0) < 3 or any(x < 0 or x % 3 for x in c):
        raise ValueError("Need n >= 5, three zeros and nonnegative multiples of three.")
    word, stages = [], []
    while any(c):
        zeros = [i for i in range(n) if c[i] == 0]
        gaps = [(zeros[(i + 1) % len(zeros)] - z - 1) % n for i, z in enumerate(zeros)]
        best = None
        for i, z in enumerate(zeros):
            local = tuple(gaps[j % len(gaps)] for j in range(i - 1, i + 3))
            for seed in templates:
                deltas = growth(seed, local)
                if deltas is None:
                    continue
                anchor = z - seed.gaps[0]
                width = seed.width + sum(deltas)
                inside = (c[(anchor + j) % n] for j in range(width))
                height = min((x for x in inside if x), default=max(c))
                extra = len(seed.moves) - (seed.width - 3)
                quality = height, -extra
                if best is None or quality > best[0]:
                    best = quality, anchor, seed, deltas
        assert best is not None
        (height, neg_extra), anchor, seed, deltas = best
        part = clipped_word(c, height, anchor, seed, deltas)
        assert len(part) == sum(min(x, height) for x in c) // 3 - neg_extra
        word.extend(part)
        stages.append((height, -neg_extra))
        c = [max(0, c[(i - height) % n] - height) for i in range(n)]
        if any(c):
            assert 11 * (c.count(0) - len(zeros)) >= len(zeros)
    return word, stages


def source_from_code(code):
    """Independently decode a general affine code by reduced adjacent swaps."""
    c = list(code)
    n = len(c)
    edges = []
    while any(c):
        i = next(j for j in range(n) if c[j] > c[(j + 1) % n])
        j = (i + 1) % n
        c[i], c[j] = c[j], c[i] - 1
        edges.append(i)
    w = list(range(n))
    for i in reversed(edges):
        j = (i + 1) % n
        wrap = n if j == 0 else 0
        w[i], w[j] = w[j] + wrap, w[i] - wrap
    return w


def apply_affine(values, word):
    n = len(values)
    values = list(values)
    for move in word:
        i = abs(move) - 1
        positions = list(range(i, i + 4))
        window = [values[j % n] + (j // n) * n for j in positions]
        rotate_linear(window, 1 if move > 0 else -1)
        for j, target in zip(positions, window):
            values[j % n] = target - (j // n) * n
    return values


def verify_words():
    tested = total = largest = 0

    def check(positive, height):
        nonlocal tested, total, largest
        n = len(positive)
        source = binary_source(positive, height)
        word = sorting_word(positive, height)
        assert apply_affine(source, word) == list(range(n))
        assert len(word) in (sum(positive) * height // 3, sum(positive) * height // 3 + 2)
        tested += 1
        total += len(word)
        largest = max(largest, n)

    for n in range(5, 13):
        for mask in range(1, 1 << n):
            if n - mask.bit_count() >= 3:
                positive = [bool(mask & (1 << i)) for i in range(n)]
                for height in (3, 6, 9):
                    check(positive, height)
    # Force multiple internal triple insertions, large heights, and every
    # circular cut convention. The theorem also permits nonminimum lifts.
    rng = random.Random(41206)
    for _ in range(180):
        n = rng.randrange(13, 120)
        zeros = set(rng.sample(range(n), rng.randrange(3, min(15, n))))
        check([i not in zeros for i in range(n)], 3 * rng.randrange(1, 17))
    # Exercise both arbitrary unbounded interior gaps of every finite word.
    padded = 0
    for seed in bridges():
        extra = tuple(12 if v is not None else 0 for v in seed.clean)
        u, a, b, v = seed.gaps
        pattern = [True]*u + [False] + [True]*(a+extra[0]) + [False]
        pattern += [True]*(b+extra[1]) + [False] + [True]*v + [False, True]*3
        for height in (3, 12, 30):
            word = word_at_bridge(pattern, height, 0, seed, extra)
            assert apply_affine(binary_source(pattern, height), word) == list(range(len(pattern)))
            padded += 1
    return tested, total, largest, padded


def verify_mixed():
    rng = random.Random(318)
    cases = moves = 0
    for _ in range(320):
        n = rng.randrange(7, 51)
        c = [3 * rng.randrange(1, 12) for _ in range(n)]
        for i in rng.sample(range(n), rng.randrange(3, max(4, n // 2))):
            c[i] = 0
        w = source_from_code(c)
        word, stages = compatible_word(c)
        assert apply_affine(w, word) == list(range(n))
        assert len(word) == sum(c) // 3 + sum(extra for _, extra in stages)
        assert len(stages) <= len(set(c) - {0})
        cases += 1
        moves += len(word)
    return cases, moves


if __name__ == "__main__":
    edges, rounds = verify_coverage()
    print(f"{len(bridges())} bridge words; {edges} uncovered edges; sink layers {rounds}")
    print(f"Largest period allowed by the compatible failure inequalities: {verify_period_bound()}")
    cases, moves, period, padded = verify_words()
    print(f"{cases} complete word replays, {moves} four-cycles, largest period {period}")
    print(f"{padded} additional replays with all available interior runs enlarged")
    cases, moves = verify_mixed()
    print(f"{cases} mixed-code words independently decoded and replayed, {moves} four-cycles")
