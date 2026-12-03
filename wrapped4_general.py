"""Construct a wrapped four-cycle word with 3*length <= d2(p) + universal_excess(n).

Positions and targets are numbered from zero. Signed moves use one-based
starts, positive for a left rotation and negative for a right rotation.
"""

from collections import deque
from functools import lru_cache
from itertools import permutations, product
import random

from wrapped4_bridge import apply_affine, binary_source, rotate_linear, sorting_word


# In six consecutive cells, move the second or third entry to the first
# position, preserving the order of every other entry.
SHORT_LEFT = {1: (1, 3, 2, 3, 3), 2: (2, 1, 2, 2)}


def minimum_lift(p):
    n = len(p)
    d = [(t - i) % n for i, t in enumerate(p)]
    lowered = sorted(range(n), key=d.__getitem__, reverse=True)[:sum(d) // n]
    for i in lowered:
        d[i] -= n
    return [i + d[i] for i in range(n)]


def inverse_lift(w):
    n = len(w)
    inv = [0] * n
    for i, value in enumerate(w):
        period, j = divmod(value, n)
        inv[j] = i - period * n
    return inv


def target(w, i):
    n = len(w)
    period, j = divmod(i, n)
    return w[j] + period * n


def outgoing_counts(w):
    n = len(w)
    return [sum(max(0, (w[i] - target(w, j) + n - 1) // n)
                for j in range(i + 1, i + n)) for i in range(n)]


def shifted(word, start, n):
    for m in word:
        position = (start + abs(m) - 1) % n + 1
        yield position if m > 0 else -position


def undo(word):
    return [-m for m in reversed(word)]


def insert_left(start, distance, n):
    """Move the entry at start+distance to start, preserving all other orders."""
    word = []
    while distance >= 3:
        distance -= 3
        word.append(-((start + distance) % n + 1))
    if distance:
        word.extend(shifted(SHORT_LEFT[distance], start, n))
    return word


@lru_cache(None)
def packet_words(width=3):
    """Shortest local words passing a three-zero packet and the given predecessors."""
    identity = tuple(range(width+3))
    words = {identity: ()}
    queue = deque([identity])
    generators = [v for j in range(1,width+1) for v in (j,-j)]
    while queue:
        source = queue.popleft()
        for move in generators:
            state = list(source)
            rotate_linear(state, move)
            endpoint = tuple(state)
            if endpoint not in words:
                words[endpoint] = words[source] + (move,)
                queue.append(endpoint)
    result = {}
    for counts in product(range(4), repeat=width):
        state = list(identity)
        for i in reversed(range(width)):
            state.insert(i + counts[i], state.pop(i))
        result[counts] = words[tuple(state)]
    return result


def grouped_packet_finish(c, cut):
    """Sweep three zeros across groups of up to three consecutive heads."""
    n = len(c)
    assert all(c[(cut+i) % n] == 0 for i in range(3))
    blocks = []
    for offset in range(3, n, 3):
        values = [c[(cut+j) % n] for j in range(offset, min(offset+3, n))]
        blocks.append((cut + offset, values + [0]*(3-len(values))))
    table = packet_words()
    word = []
    for level in range(0, max(c), 3):
        for start, values in reversed(blocks):
            counts = tuple(min(3, max(0, x-level)) for x in values)
            word.extend(shifted(table[counts], start + level, n))
    return word


def universal_excess(n):
    groups, rest = divmod(n-3, 3)
    three_head = 42 + 28*groups + (0, 14, 24)[rest]
    return min(three_head,9*n+21) if n >= 7 else three_head


def verify_packet_cost():
    table = packet_words()
    waste = {a: 3*len(w) - sum(a) for a, w in table.items()}
    assert all(waste[a] == 0 for a in product((0, 3), repeat=3))
    for width, expected in ((1, 14), (2, 24), (3, 28)):
        worst = 0
        for counts in product(range(3*width), repeat=width):
            charge = 0
            for level in range(0, max(counts), 3):
                a = tuple(min(3, max(0, x-level)) for x in counts)
                charge += waste[a + (0,)*(3-width)]
            worst = max(worst, charge)
        assert worst == expected


def general_word(p):
    """Return a verified-by-construction sorting word for any permutation, n >= 6."""
    n = len(p)
    if n < 6 or sorted(p) != list(range(n)):
        raise ValueError("Expected a permutation on at least six positions.")
    w = minimum_lift(p)
    d = [t - i for i, t in enumerate(w)]
    inverse_needed = max(d) < 3 and min(d) < -2
    if inverse_needed:
        w = inverse_lift(w)
        d = [t - i for i, t in enumerate(w)]
    cut = d.index(max(d)) + 1 if max(d) >= 3 else 0
    original = outgoing_counts(w)
    cut = next((i for i in range(n)
                if all(original[(i + j) % n] == 0 for j in range(3))), cut)
    values = [target(w, cut + j) for j in range(n)]
    word = []
    for dest in range(3):
        src = min(range(dest, n), key=values.__getitem__)
        word.extend(insert_left(cut + dest, src - dest, n))
        values.insert(dest, values.pop(src))
    c = outgoing_counts(apply_affine(w, word))
    assert all(c[(cut + j) % n] == 0 for j in range(3))
    finish = grouped_packet_finish(c, cut)
    if n >= 7:
        from wrapped4_adaptive import adaptive_finish
        adaptive = adaptive_finish(c, cut)
        if len(adaptive) < len(finish):
            finish = adaptive
    word.extend(finish)
    return undo(word) if inverse_needed else word


def arbitrary_binary_word(positive, height):
    """Sort a uniform binary affine code at any positive height, with three zeros."""
    n = len(positive)
    if n < 6 or positive.count(False) < 3 or height <= 0:
        raise ValueError("Need n >= 6, at least three zeros, and positive height.")
    r = height % 3
    clipped = height - r
    word = sorting_word(positive, clipped) if clipped else []
    if r == 0:
        return word
    active = [positive[(i - clipped) % n] for i in range(n)]
    zeros = [i for i in range(n) if not active[i]]
    gaps = [((zeros[(j + 1) % len(zeros)] - i - 1) % n, i) for j, i in enumerate(zeros)]
    if r == 1:
        for gap, before in gaps:
            word.extend(insert_left(before + 1, gap, n))
        return word
    gap, before = min(gaps)
    gather = insert_left(before + 1, gap, n)
    word.extend(gather)
    c = outgoing_counts(apply_affine(binary_source(active, 2), gather))
    assert c[before] == c[(before + 1) % n] == 0
    for j in range(1, n - 1):
        i = (before - j) % n
        if c[i]:
            word.extend(shifted(undo(SHORT_LEFT[c[i]]), i, n))
    return word


def verify():
    verify_packet_cost()
    cases = moves = 0
    rng = random.Random(13555)
    samples = [p for n in (6, 7) for p in permutations(range(n))]
    for n in (8, 9, 16, 31, 64, 122):
        samples.extend(rng.sample(range(n), n) for _ in range(30))
        samples.extend([(i + k) % n for i in range(n)] for k in range(n))
    for p in samples:
        w = minimum_lift(p)
        word = general_word(p)
        h = sum(outgoing_counts(w))
        assert 3 * len(word) <= h + 14 * len(p)
        assert 3 * len(word) <= h + universal_excess(len(p))
        assert apply_affine(w, word) == list(range(len(p)))
        cases += 1
        moves += len(word)
    print(f"{cases:,} complete words verified on their minimum lifts, {moves:,} moves")
    checked = 0
    for _ in range(2100):
        n = rng.randrange(7, 95)
        zero = set(rng.sample(range(n), rng.randrange(3, n)))
        active = [i not in zero for i in range(n)]
        height = rng.randrange(1, n + 2)
        word = arbitrary_binary_word(active, height)
        assert apply_affine(binary_source(active, height), word) == list(range(n))
        if len(zero) >= height + 16:
            assert len(word) <= (n*n//4 + 4)//3
        checked += 1
    print(f"{checked:,} arbitrary-height binary words literally replayed")
    # The two separately sorted factors cost at least 24, but this
    # physical 16-site source has a word of length 22.
    alternating = [i + (7 if i % 2 else -7) for i in range(16)]
    joint = (8, 15, 13, -16, 13, 11, -2, 9, -4, 7, 6,
             5, -8, -10, -12, 3, -15, 2, 1, 6, -3, 14)
    end = apply_affine(alternating, joint)
    assert [value % 16 for value in end] == list(range(16))


if __name__ == "__main__":
    verify()
