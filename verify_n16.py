"""Regenerate the complete d2 >= 59 layers of S16 and check their sorting words.

Run with Python 3.10+ beside n16_top_words.txt.gz. Only the standard library
is used. The exhaustive generation is justified by the rotation descent lemma
in the accompanying research note.
"""

from collections import Counter
from functools import lru_cache
import gzip
from pathlib import Path


N = 16
LOWEST = 59
IDENTITY = bytes(range(N))
TRANSLATIONS = [
    bytes.maketrans(IDENTITY, bytes((i + t) % N for i in IDENTITY))
    for t in IDENTITY
]


def orbit(p):
    reflected = bytes(-p[-i % N] % N for i in IDENTITY)
    for base in (p, reflected):
        for t, shift in enumerate(TRANSLATIONS):
            yield (base[-t:] + base[:-t]).translate(shift)


@lru_cache(maxsize=100_000)
def adjacent_distance(p):
    # The shortest lift has displacement range at most N. Subtract N at
    # the largest circular displacements until the displacement sum is zero.
    d = [(value - i) % N for i, value in enumerate(p)]
    lowered = sorted(IDENTITY, key=d.__getitem__, reverse=True)[:sum(d) // N]
    for i in lowered:
        d[i] -= N
    w = [i + dx for i, dx in enumerate(d)]
    return sum(abs((w[j] - w[i]) // N) for j in IDENTITY for i in range(j))


def top_layers():
    by_height = {h: set() for h in range(LOWEST, 65)}
    seen = set()
    multiplicities = Counter()

    def register(p, height):
        images = set(orbit(p))
        representative = min(images)
        if representative in by_height[height]:
            return
        by_height[height].add(representative)
        if height > LOWEST:
            seen.update(images)
        multiplicities[height] += len(images)

    for shift in TRANSLATIONS:
        p = IDENTITY.translate(shift)
        h = adjacent_distance(p)
        if h >= LOWEST and p not in seen:
            register(p, h)
    for h in range(64, LOWEST, -1):
        for p in by_height[h]:
            values = bytearray(p)
            for j in IDENTITY:
                for i in range(j):
                    values[i], values[j] = values[j], values[i]
                    q = bytes(values)
                    values[i], values[j] = values[j], values[i]
                    if q in seen:
                        continue
                    child_height = adjacent_distance(q)
                    if LOWEST <= child_height < h:
                        register(q, child_height)
    assert sum(v for h, v in multiplicities.items() if h > LOWEST) == len(seen)
    return by_height, multiplicities


def replay(p, moves):
    values = bytearray(p)
    for m in moves:
        assert 1 <= abs(m) <= N
        i, j, k, l = ((abs(m) - 1 + t) % N for t in range(4))
        a, b, c, d = values[i], values[j], values[k], values[l]
        values[i], values[j], values[k], values[l] = (b, c, d, a) if m > 0 else (d, a, b, c)
    return bytes(values)


def verify():
    expected, multiplicities = top_layers()
    counts = Counter()
    records = Path(__file__).with_name("n16_top_words.txt.gz")
    with gzip.open(records, "rt", encoding="ascii") as lines:
        for line in lines:
            symbols, *tokens = line.split()
            p = bytes(int(symbol, 16) for symbol in symbols)
            assert sorted(p) == list(IDENTITY)
            word = [int(token) for token in tokens]
            h = adjacent_distance(p)
            assert h >= LOWEST and h // 3 + h % 3 <= len(word) <= 22
            assert replay(p, word) == IDENTITY
            key = min(orbit(p))
            assert key in expected[h], "Unexpected or duplicate orbit"
            expected[h].remove(key)
            counts[h] += 1
    assert all(not missing for missing in expected.values()), "Missing sorting word"
    for h in sorted(counts, reverse=True):
        print(f"d2={h}: {counts[h]:,} orbits, {multiplicities[h]:,} permutations")
    print(f"{sum(counts.values()):,} words proved the upper bound for "
          f"{sum(multiplicities.values()):,} permutations")


if __name__ == "__main__":
    verify()
