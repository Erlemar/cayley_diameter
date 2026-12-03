"""Virtual rank crossings for fixed affine lifts on alternating circular sites."""

from bisect import bisect_right
from random import Random

from wrapped4_alternating import TILES, FOUR_NINE, perfect_finish
from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts, shifted, undo
from wrapped4_perfect_binary import uniform_word


def lift(pairs, height):
    return [i + (height if i % 2 == 0 else -height) for i in range(2 * pairs)]


def lower_bound(pairs, height):
    blocks, residue = divmod(height, 3)
    lower = (pairs * (2 * blocks + residue) + 1) // 2
    return lower + (pairs * height - lower) % 2


def colored_lower_bound(state, plus):
    """Return the best residue bound for one coloring of a degree-zero affine state."""
    n = len(state)
    plus = sorted(set(plus))
    plus_set = set(plus)
    minus = [i for i in range(n) if i not in plus_set]
    p, q = len(plus), len(minus)
    if not p or not q or sorted(x % n for x in state) != list(range(n)):
        raise ValueError("Expected two nonempty colors and an affine permutation")
    if sum(state) != n * (n - 1) // 2 or min(plus) < 0 or max(plus) >= n:
        raise ValueError("Use indices in the period and a degree-zero lift")
    end_plus = sorted(state[i] % n for i in plus)
    end_minus = sorted(state[i] % n for i in minus)
    shift = (sum(state[i] for i in plus) - sum(end_plus)) // n
    signs = [s for s in (-1, 1) if (q + s * p) % 3 == 0]
    bins = {s: [0, 0, 0] for s in signs}
    area = 0
    for i, start in enumerate(plus):
        laps, k = divmod(i + shift, p)
        left = bisect_right(minus, start)
        right = laps * q + bisect_right(end_minus, end_plus[k]) + shift
        length = abs(right - left)
        area += length
        for s, counts in bins.items():
            runs, extra = divmod(length, 3)
            offset = min(left, right) + s * i
            for residue in range(3):
                counts[residue] += runs + ((residue - offset) % 3 < extra)
    result = (area + 2) // 3
    for counts in bins.values():
        result = max(result, (sum(counts) - min(counts) + 1) // 2)
    return result


def height_two_split(pairs):
    """Return a shortest height-two word split where three ordered signs meet."""
    n = 2 * pairs
    if pairs % 2 == 0:
        first = [2 + 4*j for j in range(pairs // 2)]
        second = [3 + 4*j for j in range(pairs // 2)]
        return first[:2] + second[:1], first[2:] + second[1:]
    blocks = (pairs - 5) // 2
    first = [-(4 + 4*j) for j in range(blocks)]
    second = [-(3 + 4*j) for j in range(blocks)]
    return [-(n-2), -n], first + [-(n-2), n-7, n-5, n-7] + second


def exact_two_residue(pairs, height):
    """Grow a midpoint of the height-two word without any extra turns."""
    if pairs < 5 or height < 2 or height % 3 != 2:
        raise ValueError("Use at least five pairs and height two modulo three")
    n = 2 * pairs
    front, back = height_two_split(pairs)
    extra = height - 2
    middle = []
    if extra:
        origins = apply_affine(range(n), front)
        if pairs % 2 == 0:
            assert all(origins[i] % 2 == 0 for i in range(3))
            middle = uniform_word([v % 2 == 1 for v in origins], extra)
        else:
            assert all(origins[i] % 2 == 1 for i in (1, 2, 3))
            reflected = [origins[-i % n] % 2 == 0 for i in range(n)]
            reverse_word = uniform_word(reflected, extra)
            middle = [(-1 if g > 0 else 1) * (1 + (-(abs(g)-1)-3) % n) for g in reverse_word]
        assert len(middle) == pairs * extra // 3
    shift = extra if pairs % 2 == 0 else -extra
    word = list(shifted(front + middle + list(shifted(back, shift, n)), 1, n))
    assert len(word) == lower_bound(pairs, height)
    assert apply_affine(lift(pairs, height), word) == list(range(n))
    return word


def route(pairs, height):
    """Construct a word for this fixed lift; all periodic displacements are retained."""
    n = 2 * pairs
    residue = height % 3
    if residue == 2:
        return exact_two_residue(pairs, height)
    if pairs < 6 or height < 3:
        raise ValueError("Use at least six pairs and height at least three")
    if residue == 1:
        blocks = {0: [6], 1: [7], 2: [8], 3: [9], 4: [5, 5], 5: [5, 6]}[pairs % 6]
        sizes = [6] * ((pairs - sum(blocks)) // 6) + blocks
        assert sum(sizes) == pairs
        word = []
        start = 0
        for size in sizes:
            tile = FOUR_NINE if (height, size) == (4, 9) else TILES[1, size]
            word.extend(shifted(tile.moves, start, n))
            start += 2 * size
        remaining = apply_affine(lift(pairs, height), word)
        word.extend(perfect_finish(outgoing_counts(remaining)))
        assert 3 * len(word) <= pairs * height + pairs + 10
    else:
        word = uniform_word([i % 2 == 0 for i in range(n)], height)
    assert apply_affine(lift(pairs, height), word) == list(range(n))
    assert len(word) >= lower_bound(pairs, height)
    return word


def crossing_trace(pairs, height, word):
    """Keep each color in its original rank order through every physical turn."""
    n = 2 * pairs
    origin = list(range(n))
    total = [0, 0, 0]

    def at(i):
        return origin[i % n] + n * (i // n)

    for g in word:
        start = abs(g) - 1
        edges = range(start, start + 3) if g > 0 else range(start + 2, start - 1, -1)
        change = [0, 0, 0]
        for i in edges:
            a, b = at(i), at(i + 1)
            if (a - b) % 2 == 0:
                continue
            plus, minus = (a, b) if a % 2 == 0 else (b, a)
            change[(minus // 2 - plus // 2) % 3] += 1 if plus == a else -1
            origin[i % n] = b - n * (i // n)
            origin[(i + 1) % n] = a - n * ((i + 1) // n)
        for k in range(3):
            assert abs(sum(change) - change[k]) <= 2
            total[k] += change[k]
    for i, s in enumerate(origin):
        assert s + (height if s % 2 == 0 else -height) == i
    assert total == [pairs * ((height + 2 - k) // 3) for k in range(3)]


def verify():
    random = Random(53921)
    count = turns = 0
    tests = [(p, m) for p in range(6, 27) for m in range(3, 22)]
    tests.extend((p, p) for p in (32, 38, 44, 50, 56, 62, 68))
    tests.extend((p, m) for p in range(5, 36) for m in (2, 23, 41))
    for p, m in tests:
        word = route(p, m)
        loop = [random.choice((-1, 1)) * random.randint(1, 2*p) for _ in range(7)]
        cut = random.randrange(len(word) + 1)
        detour = word[:cut] + loop + list(undo(loop)) + word[cut:]
        crossing_trace(p, m, detour)
        bound = colored_lower_bound(lift(p, m), range(0, 2*p, 2))
        assert bound + (p*m - bound) % 2 == lower_bound(p, m)
        count += 1
        turns += len(detour)
    print(f"{count:,} fixed lifts, {turns:,} signed four-turns with virtual rank checks.")
    for n in range(6, 37):
        for _ in range(45):
            steps = random.randrange(1, 3*n)
            word = [random.choice((-1, 1))*random.randint(1, n) for _ in range(steps)]
            state = apply_affine(range(n), word)
            plus = random.sample(range(n), random.randrange(1, n))
            assert colored_lower_bound(state, plus) <= steps
    print("1,395 unrestricted affine words checked with independently chosen colors.")
    print(f"100-site half-turn: physical 834, alternating minimum lift exactly {len(route(50, 50))}.")


if __name__ == "__main__":
    verify()
