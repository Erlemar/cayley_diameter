"""Sort translated rearrangements of ordered triples with one short interval.

The interval of one or two sites can move independently of every triple.
Signed turns use one-based starting sites on the fixed labeled circle.
"""

from itertools import permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_rotation_words import parity_bound, rotation_word
from wrapped4_runs import gather, rectangle
from wrapped4_single_site import turn


def split_runs(x):
    n = len(x)
    breaks = [i for i in range(n) if x[i] != (x[i - 1] + 1) % n]
    blocks = []
    for i, start in enumerate(breaks):
        length = (breaks[(i + 1) % len(breaks)] - start) % n
        short = length % 3
        if short:
            blocks.append((start, short))
        blocks.extend(((start + j) % n, 3) for j in range(short, length, 3))
    return blocks


def sorting_word(x):
    n = len(x)
    if n < 9 or n % 3 == 0 or sorted(x) != list(range(n)):
        raise ValueError("Expected a permutation on 3k+1 or 3k+2 sites, with at least nine sites.")
    blocks = split_runs(x)
    if not blocks:
        return rotation_word(n, x[0]), x[0] * (n - x[0])
    short = [block for block in blocks if block[1] < 3]
    if len(short) != 1:
        raise ValueError("More than one increasing circular run has a remainder modulo three.")
    exception = short[0]
    b = max(v - i for i, v in enumerate(minimum_lift(x)))
    fixed = [(i, w) for i, w in blocks if (x[i] - i) % n == b]
    seam = fixed[0][0]

    def rises(start, cut):
        return (x[start] - b - cut) % n > (start - cut) % n

    quota = b - sum(w for i, w in blocks if rises(i, seam))
    assigned = {}
    donor = None
    for start, width in fixed:
        take = min(quota, width)
        if 0 < take < width:
            donor = (start, width, take)
        assigned[start] = take
        quota -= take
    assert quota == 0
    if donor is not None:
        start, width, take = donor
        # Decide the short interval's band with the seam at the donor.
        # Its sign stays constant when the seam moves inside this fixed block.
        sx, sw = exception
        same = (exception == (start, width) or
                (assigned[sx] == sw if sx in assigned else rises(sx, start)))
        first = take if same else width - take
        seam = (start + width - first) % n
        blocks.remove((start, width))
        blocks.extend(((start, width - first), (seam, first)))
        assigned[start] = 0 if same else width - first
        assigned[seam] = first if same else 0

    blocks.sort(key=lambda item: (item[0] - seam) % n)
    lengths, selected, other = {}, [], []
    for start, width in blocks:
        target = (x[start] - b - seam) % n
        assert target + width <= n
        lengths[target] = width
        upper = assigned[start] == width if start in assigned else rises(start, seam)
        (selected if upper else other).append(target)
    assert sum(lengths[v] for v in selected) == b
    front = gather(list(lengths), sorted(selected), lengths)
    back = gather(sorted(lengths), other, lengths)
    area = sum(a * c for _, a, c in front + back)
    first = [m for start, a, c in front for m in rectangle(a, c, start)]
    second = [m for start, a, c in back for m in rectangle(a, c, start)]
    return list(shifted(first, seam, n)) + list(shifted(undo(second), seam + b, n)), area


def verify():
    cases = total = 0
    rng = Random(261122)
    for triples in range(3, 26):
        for short in (1, 2):
            n = 3 * triples + short
            widths = [short] + [3] * triples
            starts = [sum(widths[:i]) for i in range(triples + 1)]
            arrangements = (permutations(range(triples + 1)) if triples <= 4 else
                            (rng.sample(range(triples + 1), triples + 1) for _ in range(35)))
            for order in arrangements:
                source = [v for j in order for v in range(starts[j], starts[j] + widths[j])]
                for offset in range(n) if triples <= 4 else (rng.randrange(n),):
                    seam = rng.randrange(n)
                    x = [(source[(i + seam) % n] + offset) % n for i in range(n)]
                    word, area = sorting_word(x)
                    assert area == sum(outgoing_counts(minimum_lift(x)))
                    if short == 1:
                        assert len(word) == parity_bound(area) and area % 3 != 2
                    else:
                        assert len(word) <= parity_bound(area) + 2 and 3 * len(word) <= area + 8
                        if any((v - i) % n != x[0] for i, v in enumerate(x)):
                            b = max(v - i for i, v in enumerate(minimum_lift(x)))
                            assert b * (n - b) - area >= 6
                    assert len(word) <= (n * n // 4 + 4) // 3
                    for m in word:
                        turn(x, abs(m) - 1, 4, 1 if m > 0 else -1)
                    assert x == list(range(n))
                    cases += 1
                    total += len(word)
    print(f"Checked {cases} translated arrangements and replayed {total} physical turns.")


if __name__ == "__main__":
    verify()
