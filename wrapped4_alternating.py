"""Sharp physical upper bound for opposite shifts on alternating sites.

For n=2p, alternating_word(p, M) sorts the physical permutation whose odd
positions move by M and even positions by -M, for every p >= 6. The returned
signed, one-based starts use the same convention as wrapped4_bridge.py.
"""

from dataclasses import dataclass
import random

from wrapped4_bridge import apply_affine, binary_source, sorting_word
from wrapped4_general import insert_left, outgoing_counts, shifted


@dataclass(frozen=True)
class Tile:
    pairs: str
    moves: tuple
    charge: int  # Extra adjacent length of the lift plus waste of the moves.
    minimum_base: int = 3


# The first cell of each interval is the odd cell of its first pair.
# N leaves the pair at its minimum lift. U raises its even target by n,
# and D lowers its odd target by n. The next tile also starts with N.
TILES = {
    (1, 5): Tile("N"*5, (5, 3, 1, -4, 7, 6), 10),
    (1, 6): Tile("N"*6, (3, 4, 1, 7, -4, -6, -9), 6),
    (1, 7): Tile("N"*7, (7, -4, -1, -11, -10, 8, 10), 14),
    (1, 8): Tile("N"*8, (-3, 1, -2, -5, 4, -7, -9, 11, -10, -13), 10),
    (1, 9): Tile("N"*9, (-15, -12, 7, 10, 8, -4, -1, 9, 6), 18, 6),
    (2, 6): Tile("N"*6, (1, 5, 9, 6, -4), 12),
    (2, 7): Tile("N"*7, (1, 4, 11, 7, 8, 6), 10),
    (2, 8): Tile("N"*8, (9, 13, 5, 10, 1, -8), 14),
    (2, 9): Tile("N"*9, (-7, 10, 1, 15, 4, -6), 12),
    (2, 10): Tile("N"*10, (7, -8, 17, 5, 13, 1, 14), 16),
    (2, 11): Tile("N"*11, (5, 8, 19, 15, 11, 1, 12, 10), 14),
}
FOUR_NINE = Tile("N"*9, (5, -4, -7, -1, -9, -15, -12, 10), 18)
FIVE_RAISED = Tile("NUNDN", (-1, 5, -3, 4, -7), 4)
EIGHT_RAISED = Tile("NUNDNNNN", (-1, 5, 13, 4, -2, 9, 4, 10, -6, -7), 8)
TEN_RAISED = Tile("NNNUNDNNNN", (1, 13, -5, 17, 9, 8, -6, 8, -10, 14, -11), 10)


def gap_lift(gaps, raised, lowered):
    """Lift and code for a uniform height one below the number of zeros.

    raised contains zero-block indices. lowered contains physical indices
    of originally positive rows. Their sizes agree. Returns (lift, code,
    excess over minimum length), also for nonuniform gaps.
    """
    z = len(gaps)
    n = sum(gaps) + z
    m = z - 1
    if z < 2 or any(g < 0 for g in gaps) or len(raised) != len(lowered):
        raise ValueError("Invalid gap or winding data.")
    if not set(raised) <= set(range(z)):
        raise ValueError("Raised indices must identify zero blocks.")
    w, code = [], []
    excess = 0
    for j, g in enumerate(gaps):
        i = len(w)
        up = j in raised
        if i in lowered:
            raise ValueError("A lowered site must be an originally positive row.")
        rest = range(i + 1, i + g + 1)
        a = sum(t in lowered for t in rest)
        w.append(i + g + 1 + m - (0 if up else n))
        code.append(m + g + 1 if up else a)
        for t in rest:
            w.append(t + m - (n if t in lowered else 0))
            code.append(0 if t in lowered else m + int(up))
        if up:
            excess += 2 * (1 + g - a)
    if not set(lowered) <= set(range(n)):
        raise ValueError("Lowered indices must identify sites in the period.")
    return w, code, excess


def adjacent_steps(move):
    i = abs(move) - 1
    return range(i, i + 3) if move > 0 else range(i + 2, i - 1, -1)


def uniform_symbols(r, pairs):
    # An entry (a,b) represents a*H+b, where M=H+r and 3 divides H.
    raw = []
    for pair in pairs:
        raw.extend({
            "N": ((0, 0), (1, r)),
            "U": ((1, r + 2), (1, r + 1)),
            "D": ((0, 1), (0, 0)),
        }[pair])
    return raw[1:] + raw[:1]


def certify_tile(tile, r, fixed_base=None):
    """Check each comparison for the whole half-line H >= minimum_base."""
    c = uniform_symbols(r, tile.pairs)
    assert tile.pairs[0] == "N" and tile.pairs.count("U") == tile.pairs.count("D")
    charge = 4 * tile.pairs.count("U")
    base = tile.minimum_base if fixed_base is None else fixed_base
    for move in tile.moves:
        assert 1 <= abs(move) <= len(c) - 3
        for i in adjacent_steps(move):
            (a, b), (u, v) = c[i:i + 2]
            descent = a*base + b > u*base + v
            if fixed_base is None and a != u:
                assert descent == (a > u), "Comparison could change above the base"
            if descent:
                c[i:i + 2] = [(u, v), (a, b - 1)]
            else:
                c[i:i + 2] = [(u, v + 1), (a, b)]
                charge += 2
    assert all((a*base + b) % 3 == 0 and a*base + b >= 0 for a, b in c)
    assert any(c[i:i + 3] == [(0, 0)]*3 for i in range(len(c) - 2)) or (
        fixed_base is not None and any(
            all(a*base + b == 0 for a, b in c[i:i + 3]) for i in range(len(c) - 2)
        )
    )
    assert charge == tile.charge


def perfect_finish(code):
    n = len(code)
    c = list(code)
    assert all(x >= 0 and x % 3 == 0 for x in c)
    packet = next(i for i in range(n) if all(c[(i+j) % n] == 0 for j in range(3)))
    left = sum(c) // 3
    word = []
    while len(word) < left:
        i = (packet - 1) % n
        if c[i]:
            word.append(i + 1)
            c[(i + 3) % n], c[i] = c[i] - 3, 0
        packet = i
    return word


def select_tiles(p, m):
    r = m % 3
    if p - m >= 2:
        block = 5 if r == 1 else 6
        last = block + (p - block) % block
        final_tile = FOUR_NINE if (m, last) == (4, 9) else TILES[r, last]
        return [TILES[r, block]] * ((p - last) // block) + [final_tile]
    if r == 1:
        five, six, eight = FIVE_RAISED, TILES[1, 6], TILES[1, 8]
        base = 8 + (p - 8) % 15
        covers = {8: [eight], 11: [five, six], 14: [eight, six],
                  17: [five, six, six], 20: [five]*4}
        return covers[base] + [five] * ((p - base) // 5)
    if p == 9:
        return [TILES[2, 9]]
    a, b = EIGHT_RAISED, TEN_RAISED
    base = 15 + (p - 15) % 24
    covers = {
        15: [TILES[2, 7], a], 18: [a, b], 21: [TILES[2, 11], b],
        24: [a]*3, 27: [TILES[2, 7], b, b], 30: [b]*3,
        33: [TILES[2, 7], a, a, b], 36: [a, a, b, b],
    }
    return covers[base] + [a] * ((p - base) // 8)


def tiled_word(p, m):
    tiles = select_tiles(p, m)
    pairs = "".join(tile.pairs for tile in tiles)
    assert len(pairs) == p
    if "U" in pairs:
        assert m == p - 1
        raised = {i for i, s in enumerate(pairs) if s == "U"}
        lowered = {2*i + 1 for i, s in enumerate(pairs) if s == "D"}
        source, _, _ = gap_lift([1]*p, raised, lowered)
    else:
        source = [i + (m if i % 2 else -m) for i in range(2*p)]
    prefix = []
    start = 1
    for tile in tiles:
        prefix.extend(shifted(tile.moves, start, 2*p))
        start += 2 * len(tile.pairs)
    after = apply_affine(source, prefix)
    word = prefix + perfect_finish(outgoing_counts(after))
    assert 3 * len(word) == p*m + sum(tile.charge for tile in tiles)
    return word


def half_turn_word(p):
    # Exchange ordered blocks A and B on a line. Remove triples from
    # the front of A and then from the end of B at exact crossing cost.
    b = 3 + p % 3
    word = []
    for start in range(0, p - b, 3):
        # Move the final three of the remaining A across B.
        word.extend(-m for m in range(p - 3 - start + 1, p - 3 - start + p + 1))
    for size in range(p, b, -3):
        # Move the leading triple of B left through the residual A.
        offset = p - size
        word.extend(offset + j + 1 for j in reversed(range(b)))
    base_word = {
        3: (-1, -2, -3), 4: (-2, -3, 1, -4, -5, 3),
        5: (-3, -4, -5, 2, 1, -6, -7, 4, 4),
    }[b]
    word.extend(shifted(base_word, p - b, 2*p))
    return word


def matching_word(p, offset):
    groups = [3] * (p // 3)
    if p % 3:
        groups.append(p % 3)
    small = {1: (1, 3, 2, 3, 3), 2: (2, 3, -1, -3), 3: (1, 2, 3, 3, -2)}
    word = []
    for size in groups:
        word.extend(shifted(small[size], offset, 2*p))
        offset += 2*size
    return word


def repeat_period(word, period, n):
    assert n % period == 0 and period >= 4
    return [m for move in word for start in range(0, n, period)
            for m in shifted([move], start, n)]


def alternating_word(p, m):
    """Return a physical word; the height is allowed to be any integer."""
    if p < 6:
        raise ValueError("Need at least six pairs.")
    n = 2*p
    m %= n
    if m > p:
        return list(shifted(alternating_word(p, n - m), 1, n))
    if m == 0:
        return []
    if m == p:
        return half_turn_word(p)
    if m == 1:
        return matching_word(p, 1)
    if m == 2:
        if p % 2 == 0:
            return repeat_period((2, 3), 4, n)
        if p == 7:
            return [2, 3, -4, 6, 7, -8, 10, 11, 13, -2, 8, -11, -9, 13, 1, -12]
        if p == 9:
            return repeat_period((2, 3, -4, -2, 6, 1), 6, n)
        return matching_word(p, 1) + matching_word(p, 0)
    if m % 3 == 0:
        return sorting_word([i % 2 == 1 for i in range(n)], m)
    if (p, m) == (6, 5):
        return [2, -4, -6, 3, 10, 1, -7, -9, 6, -10, -12, 2]
    if (p, m) == (12, 11):
        base = (2, -4, -6, 3, -8, -10, 1, 12, 11, -2, -5, -7,
                -8, -9, 6, -10, -2, 5, -7, 4, -11, 2, 12, -10)
        return repeat_period(base, 12, n)
    return tiled_word(p, m)


def nonuniform_gap_word(gaps):
    """Return a word and a rigorous charge bound for M=z-1 congruent to 1.

    The physical cap holds if p*M + charge <= 3*B(n). The word still sorts
    the permutation when that sufficient inequality fails.
    """
    z = len(gaps)
    m = z - 1
    if m < 4 or m % 3 != 1 or any(g < 0 for g in gaps):
        raise ValueError("Need nonnegative gaps with z-1 in 4,7,10,...")
    positions = []
    n = 0
    for g in gaps:
        positions.append(n)
        n += g + 1
    # Cut immediately after an exceptional gap so no run of ones is split.
    cut = next(((i+1) % z for i, g in enumerate(gaps) if g != 1), 0)
    order = [(cut+i) % z for i in range(z)]
    raised, lowered = set(), set()
    prefix = []
    normal_charge = tiles = step = 0
    while step < z:
        block = order[step:step+5]
        j = block[0]
        start = positions[j] + 1
        if len(block) == 5 and all(gaps[i] == 1 for i in block):
            raised.add(block[1])
            lowered.add(positions[block[3]] + 1)
            prefix.extend(shifted(FIVE_RAISED.moves, start, n))
            tiles += 1
            step += 5
        else:
            g = gaps[j]
            part = insert_left(start, g, n)
            prefix.extend(part)
            normal_charge += 3*len(part) - g
            step += 1
    w, _, increase = gap_lift(gaps, raised, lowered)
    c = outgoing_counts(apply_affine(w, prefix))
    if tiles:
        tail = perfect_finish(c)
    else:
        assert all(x in (0, m-1) for x in c)
        tail = sorting_word([x > 0 for x in c], m-1)
    charge = increase + normal_charge + (0 if tiles else 6)
    assert 3*(len(prefix) + len(tail)) <= sum(gaps)*m + charge
    return prefix + tail, charge


def verify():
    for (r, _), tile in TILES.items():
        certify_tile(tile, r)
    certify_tile(FOUR_NINE, 1, 3)
    for r, tile in ((1, FIVE_RAISED), (2, EIGHT_RAISED), (2, TEN_RAISED)):
        certify_tile(tile, r)
    rng = random.Random(130944)
    for _ in range(300):
        z = rng.randrange(3, 24)
        gaps = [rng.randrange(8) for _ in range(z)]
        support = [v for g in gaps for v in [False] + [True]*g]
        sites = [i for i, positive in enumerate(support) if positive]
        k = rng.randrange(min(z, len(sites)) + 1)
        raised = set(rng.sample(range(z), k))
        lowered = set(rng.sample(sites, k))
        w, c, excess = gap_lift(gaps, raised, lowered)
        ordinary = binary_source(support, z - 1)
        n = len(w)
        assert all((x-y) % n == 0 for x, y in zip(w, ordinary))
        assert sum(w) == n*(n-1)//2 and c == outgoing_counts(w)
        assert sum(c) == sum(gaps)*(z-1) + excess
    cases = moves = 0
    tests = [(p, m) for p in range(6, 44) for m in range(2*p)]
    tests.extend((p, p-d) for p in range(45, 131, 5) for d in (0, 1, 2, 3, 7))
    for p, m in tests:
        word = alternating_word(p, m)
        w = [i + (m if i % 2 else -m) for i in range(2*p)]
        end = apply_affine(w, word)
        assert [x % (2*p) for x in end] == list(range(2*p)), (p, m, word)
        assert len(word) <= (p*p + 4)//3, (p, m, len(word))
        cases += 1
        moves += len(word)
    print(f"{len(TILES) + 3} symbolic tile families, one fixed-height tile, 300 general lift checks")
    print(f"{cases:,} complete alternating words, {moves:,} physical four-cycles")
    covered = 0
    for _ in range(180):
        z = 5 + 3*rng.randrange(14)
        gaps = [1] * z
        for j in rng.sample(range(z), rng.randrange(z + 1)):
            gaps[j] = rng.choice((0, 2, 3, 4, 7))
        support = [v for g in gaps for v in [False] + [True]*g]
        word, charge = nonuniform_gap_word(gaps)
        n = len(support)
        end = apply_affine(binary_source(support, z-1), word)
        assert [x % n for x in end] == list(range(n))
        covered += sum(gaps)*(z-1) + charge <= 3*((n*n//4 + 4)//3)
    print(f"180 nonuniform words replayed, {covered} meet the sharp cap by the charge test")


if __name__ == "__main__":
    verify()
