"""Shortest stable four-turn words for linear gathers and uniform affine codes."""
from functools import lru_cache
from itertools import product
from random import Random

from wrapped4_bridge import Bridge, apply_affine, binary_source, sorting_word, word_at_bridge
from wrapped4_prescribed_turns import add_triple, short_shuffle


def perfect_gather(bits):
    """Return a stable area/3 word on the line, or None if none exists."""
    stack, deletions = [], []
    for value in bits:
        if value not in (0, 1):
            raise ValueError("Expected a binary mask.")
        stack.append(value)
        if len(stack) >= 3 and stack[-3:] == [value] * 3:
            del stack[-3:]
            deletions.append((len(stack), value))
    if stack != [0] * (bits.count(0) % 3) + [1] * (bits.count(1) % 3):
        return None
    word = []
    for start, value in reversed(deletions):
        word = add_triple(stack, word, start, value)
        stack[start:start] = [value] * 3
    assert list(bits) == stack
    return word


def perfect_bridge(g, h):
    """Pass three marked labels through g+h tokens with a specified midpoint."""
    if min(g, h) < 0 or g % 3 or h % 3:
        raise ValueError("The two gaps must be nonnegative multiples of three.")
    left = list(range(3, 3 + g + h, 3)) + list(range(2, 2 + g, 3))
    right = list(range(2 + g, 2 + g + h, 3)) + list(range(1, 1 + g + h, 3))
    return Bridge(3 + g + h, len(left), tuple(left + right), (0, g, h, 0), (None, None))


def single_direction(w, sign):
    """Greedily apply all available reduced four-turns of one given sign."""
    values = list(w)
    n = len(values)
    word = []
    while True:
        extended = values + [v + n for v in values[:3]]
        for i in range(n):
            a, b, c, d = extended[i:i+4]
            if (sign == 1 and a > max(b, c, d)) or (sign == -1 and d < min(a, b, c)):
                move = sign * (i + 1)
                word.append(move)
                values = apply_affine(values, [move])
                break
        else:
            return word if values == list(range(n)) else None


def uniform_word(positive, height):
    """Return a shortest word for this affine lift, allowing both directions."""
    n = len(positive)
    zeros = [i for i, active in enumerate(positive) if not active]
    z = len(zeros)
    if n < 5 or z < 3 or height <= 0 or height % 3:
        raise ValueError("Need at least five sites, three zeros and a positive triple height.")
    if z == n:
        return []
    gaps = [(value - zeros[j-1] - 1) % n for j, value in enumerate(zeros)]
    for j, g in enumerate(gaps):
        h = gaps[(j+1) % z]
        if g % 3 == h % 3 == 0:
            return word_at_bridge(positive, height, zeros[j-1], perfect_bridge(g, h), (0, 0))
    # The left drift of zero j is the number of positives in its preceding height gaps.
    laps, rest = divmod(height, z)
    incoming = laps * sum(gaps) + sum(gaps[-rest:]) if rest else laps * sum(gaps)
    residues = []
    for j in range(z):
        incoming += gaps[j] - gaps[(j-rest) % z]
        residues.append(incoming % 3)
    if max(gaps) >= 3 and not any(residues):
        word = single_direction(binary_source(positive, height), -1)
        assert word is not None
        return word
    word = sorting_word(positive, height)
    assert len(word) == sum(positive) * height // 3 + 2
    return word


@lru_cache(maxsize=None)
def admits_reduced_word(w):
    """Exhaust the directed affine search independently of the gap criterion."""
    n = len(w)
    if all(v == i for i, v in enumerate(w)):
        return True
    extended = list(w) + [v+n for v in w[:3]]
    for i in range(n):
        a, b, c, d = extended[i:i+4]
        candidates = []
        if a > max(b, c, d):
            candidates.append(i+1)
        if d < min(a, b, c):
            candidates.append(-i-1)
        for letter in candidates:
            if admits_reduced_word(tuple(apply_affine(w, [letter]))):
                return True
    return False


def verify():
    line_count = 0
    for n in range(13):
        for bits in product((0, 1), repeat=n):
            word = perfect_gather(bits)
            assert (word is None) == (short_shuffle(bits) is None)
            if word is not None:
                target = [i for i, v in enumerate(bits) if v == 0]
                target += [i for i, v in enumerate(bits) if v == 1]
                assert apply_affine(range(n), word) == target
            line_count += 1
    perfect = extra = 0
    for n in range(5, 12):
        for bits in product((False, True), repeat=n):
            if sum(bits) == 0 or bits.count(False) < 3:
                continue
            for height in (3, 6, 9):
                w = binary_source(bits, height)
                word = uniform_word(bits, height)
                assert apply_affine(w, word) == list(range(n))
                equality = 3 * len(word) == height * sum(bits)
                assert equality == admits_reduced_word(tuple(w))
                perfect += equality
                extra += not equality
        admits_reduced_word.cache_clear()
    rng = Random(810766)
    for _ in range(400):
        n = rng.randrange(12, 100)
        bits = [rng.randrange(2) for _ in range(n)]
        height = 3 * rng.randrange(1, 50)
        w = binary_source(bits, height)
        assert apply_affine(w, uniform_word(bits, height)) == list(range(n))
    print(f"Checked {line_count} linear masks and {perfect+extra} affine lifts "
          f"({perfect} perfect and {extra} requiring two extra moves), plus 400 larger words.")


if __name__ == "__main__":
    verify()
