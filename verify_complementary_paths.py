"""Reconstruct complementary-width permutations from two colored Motzkin steps."""

from itertools import permutations
from random import Random

from wrapped4_general import outgoing_counts


def paths(length, height=0, prefix=()):
    if length == 0:
        if height == 0:
            yield prefix
        return
    for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
        next_height = height + 1 - a - b
        if 0 <= next_height < length:
            yield from paths(length - 1, next_height, prefix + ((a, b),))


def decode(path):
    n = len(path)
    source = [[j for j, (a, _) in enumerate(path) if a == bit] for bit in (0, 1)]
    target = [[j for j, (_, b) in enumerate(path) if b != bit] for bit in (0, 1)]
    y = [None] * n
    for rows, columns in zip(source, target):
        assert len(rows) == len(columns)
        for i, j in zip(rows, columns):
            y[i] = j
    return y, set(source[0])


def encode(y, right):
    target_right = {y[i] for i in right}
    return tuple((int(i not in right), int(i in target_right)) for i in range(len(y)))


def check_path(path):
    n = len(path)
    y, right = decode(path)
    q = len(right)
    p = n - q
    assert encode(y, right) == path
    assert all(y[i] >= i if i in right else y[i] <= i for i in range(n))
    w = [j + q - n * (i in right) for i, j in enumerate(y)]
    delta = [j - i for i, j in enumerate(w)]
    assert sum(delta) == 0 and max(delta) - min(delta) <= n
    assert sum(outgoing_counts(w)) == sum(max(t, 0) for t in delta)
    level = area = start = 0
    sizes = []
    for i, (a, b) in enumerate(path):
        level += 1 - a - b
        assert level >= 0
        area += level
        if level == 0:
            assert sorted(y[start:i + 1]) == list(range(start, i + 1))
            sizes.append(i + 1 - start)
            start = i + 1
    assert start == n
    assert area == sum(outgoing_counts(y)) == p * q - sum(outgoing_counts(w))
    assert area >= n - len(sizes)
    assert sizes.count(1) == sum(i == v for i, v in enumerate(y))
    if 1 not in sizes:
        assert sum(k for k in sizes if k != 2) <= 3 * (2 * area - n)
    return tuple(y), tuple(sorted(right))


def verify():
    total = 0
    for n in range(2, 10):
        represented = {check_path(path) for path in paths(n)}
        total += len(represented)
        if n > 7:
            continue
        actual = set()
        for y in permutations(range(n)):
            stationary = [i for i, j in enumerate(y) if i == j]
            positive = {i for i, j in enumerate(y) if i < j}
            for mask in range(1 << len(stationary)):
                right = positive | {i for j, i in enumerate(stationary) if mask >> j & 1}
                path = encode(y, right)
                if decode(path)[0] == list(y):
                    actual.add((y, tuple(sorted(right))))
        assert represented == actual
    rng = Random(109971)
    for _ in range(500):
        n = rng.randrange(12, 100)
        h = 0
        path = []
        for i in range(n):
            step = rng.choice([(a, b) for a in (0, 1) for b in (0, 1)
                               if 0 <= h + 1 - a - b <= n - i - 1])
            path.append(step)
            h += 1 - sum(step)
        check_path(tuple(path))
    print("Checked", total, "colored paths through nine sites and 500 larger inputs")


if __name__ == "__main__":
    verify()
