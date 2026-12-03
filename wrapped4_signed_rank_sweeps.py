"""Labeled clockwise and counterclockwise rank sweeps in two cyclic classes."""
from itertools import product
from random import Random

from wrapped4_bridge import apply_affine, sorting_word
from wrapped4_general import outgoing_counts, shifted


def rank_lift(colors, forward, backward):
    """The final layout is translated by backward - forward."""
    n = len(colors)
    lift = [0] * n
    for color, jump in ((1, forward), (0, -backward)):
        sites = [i for i, value in enumerate(colors) if value == color]
        for rank, i in enumerate(sites):
            lap, destination = divmod(rank + jump, len(sites))
            lift[i] = sites[destination] + n * lap + backward - forward
    return lift


def minimum_quota(colors, forward, backward):
    n = len(colors)
    p = sum(colors)
    q = n - p
    width = q + forward - backward
    if min(p, q) == 0 or min(forward, backward) < 0:
        raise ValueError("Use two nonempty classes and nonnegative ranks.")
    if width < 0 or width > n:
        return False
    doubled = colors + colors
    total = sum(doubled[:width])
    for j in range(n):
        if total < forward:
            return False
        total += doubled[j + width] - doubled[j]
    return True


def sweep_word(colors, forward, backward):
    """Return physical moves for a pair of three-divisible rank advances."""
    n = len(colors)
    if min(forward, backward) < 0 or forward % 3 or backward % 3:
        raise ValueError("The two ranks must be nonnegative multiples of three.")
    word = []
    if forward:
        reflected = [1 - bit for bit in reversed(colors)]
        for move in sorting_word(reflected, forward):
            start = (n - 4 - (abs(move) - 1)) % n
            word.append(-(start + 1) if move > 0 else start + 1)
    if backward:
        word.extend(shifted(sorting_word(colors, backward), -forward, n))
    return word


def verify():
    quota_tests = endpoints = turns = 0
    rng = Random(261122)
    for n in range(7, 16):
        masks = (product((0, 1), repeat=n) if n <= 10 else
                 (tuple(rng.randrange(2) for _ in range(n)) for _ in range(120)))
        for colors in masks:
            p, q = sum(colors), n - sum(colors)
            if not min(p, q):
                continue
            for u in range(0, p + 2):
                for v in range(0, q + 2):
                    w = rank_lift(colors, u, v)
                    delta = [j - i for i, j in enumerate(w)]
                    assert minimum_quota(colors, u, v) == (max(delta) - min(delta) <= n)
                    quota_tests += 1
                    if u % 3 or v % 3 or (u and p < 3) or (v and q < 3):
                        continue
                    word = sweep_word(colors, u, v)
                    length = q * u + p * v
                    assert sum(outgoing_counts(w)) == length
                    assert 3 * len(word) <= length + 6 * ((u > 0) + (v > 0))
                    assert list(apply_affine(w, word)) == list(range(n))
                    endpoints += 1
                    turns += len(word)
    print(f"Checked {quota_tests} minimum-lift quotas and replayed {endpoints} words ({turns} turns).")


if __name__ == "__main__":
    verify()
