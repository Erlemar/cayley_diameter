"""Local permutations that make the outgoing affine counts divisible by three."""

from itertools import permutations, product
from random import Random

from wrapped4_alternating import perfect_finish
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts, shifted

# Each local word changes one zero winding up and one positive winding down.
TILES = {
    "A": ("PNPPNPNPNPN", 6, 3, (-8, 7, -6, -1)),
    "B": ("PNNPNNPNPNPN", 4, 8, (7, 1, -3, 6, -9, -4, 6, 5)),
}


def interval_orders(targets, counts):
    """Yield source-index orders and the new outgoing counts on the interval.

    targets are the actual lifted integer targets in increasing source order.
    counts are their outgoing inversion counts on the entire affine line.
    """
    if len(targets) != len(counts) or len(set(targets)) != len(targets):
        raise ValueError("Expected one inversion count per distinct interval target")
    order = sorted(range(len(targets)), key=targets.__getitem__)
    exterior = [counts[i] - sum(v < targets[i] for v in targets[i+1:])
                for i in range(len(targets))]
    if min(exterior, default=0) < 0:
        raise ValueError("A global count is smaller than its contribution inside the interval")
    choices = [range((-exterior[i]) % 3, rank+1, 3) for rank, i in enumerate(order)]
    for later in product(*choices):
        destination = []
        after = [0] * len(order)
        for rank, (i, h) in enumerate(zip(order, later)):
            destination.insert(rank-h, i)
            after[i] = exterior[i] + h
        yield tuple(destination), tuple(after[i] for i in destination)


def one_spare_word(tiles):
    """Sort any circular concatenation of A,B with a B and q-1=1 modulo 3."""
    tiles = tuple(tiles)
    if any(t not in TILES for t in tiles) or "B" not in tiles:
        raise ValueError("Expected a word in A and B containing B")
    bits = "".join(TILES[t][0] for t in tiles)
    n = len(bits)
    zeros = [i for i, label in enumerate(bits) if label == "N"]
    q = len(zeros)
    if q % 3 != 2:
        raise ValueError("This construction uses a height congruent to one modulo three")
    height = q-1
    lift = [i+height for i in range(n)]
    for j, i in enumerate(zeros):
        lift[i] = zeros[(j+1) % q] + (n if j+1 == q else 0) + height - n
    prefix, start = [], 0
    for t in tiles:
        pattern, up, down, moves = TILES[t]
        lift[start+up] += n
        lift[start+down] -= n
        prefix.extend(shifted(moves, start, n))
        start += len(pattern)
    code = outgoing_counts(apply_affine(lift, prefix))
    assert all(v % 3 == 0 for v in code)
    word = prefix + perfect_finish(code)
    assert 3*len(word) == (n-q)*height + 6*tiles.count("A") + 4*tiles.count("B")
    return [v % n for v in lift], word


def verify():
    rng = Random(526071)
    checked = tiled = turns = 0
    for n in range(6, 11):
        for _ in range(120):
            x = list(range(n))
            rng.shuffle(x)
            w = minimum_lift(x)
            i, j = rng.sample(range(n), 2)
            w[i] += n
            w[j] -= n
            cut = rng.randrange(n)
            lift = [w[(cut+t) % n] + n*((cut+t)//n) - cut for t in range(n)]
            width = rng.randrange(1, 7)
            predictions = dict(interval_orders(lift[:width], outgoing_counts(lift)[:width]))
            actual = {}
            for p in permutations(range(width)):
                bent = [lift[i] for i in p] + lift[width:]
                code = tuple(outgoing_counts(bent)[:width])
                if all(v % 3 == 0 for v in code):
                    actual[p] = code
            assert predictions == actual
            checked += 1
    for count in range(1, 34):
        for _ in range(12):
            tiles = rng.choices(tuple(TILES), k=count)
            if "B" not in tiles or (5*tiles.count("A")+7*tiles.count("B")) % 3 != 2:
                continue
            x, word = one_spare_word(tiles)
            n = len(x)
            assert len(word) <= (n*n//4+4)//3
            # Recompute the endpoint directly on the physical labels.
            for g in word:
                pos = [(abs(g)-1+j) % n for j in range(4)]
                block = [x[i] for i in pos]
                for j, i in enumerate(pos):
                    x[i] = block[(j + (1 if g > 0 else -1)) % 4]
            assert x == list(range(n))
            tiled += 1
            turns += len(word)
    print(f"{checked} exact interval-order comparisons, {tiled} circular words, {turns} turns")


if __name__ == "__main__":
    verify()
