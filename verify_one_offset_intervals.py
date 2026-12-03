"""Check the parity bounds and physical words for two intervals displaced by one site."""

from itertools import product
from math import comb
from pathlib import Path
from random import Random

from verify_triple_tiles import turn
from wrapped4_general import shifted, undo
from wrapped4_intervals import check


def linear_radius(w):
    return (comb(w, 2) + 4) // 3


def parity_radius(w, p):
    radius = linear_radius(w)
    return radius - (radius - p) % 2


def exchange_price(w):
    return w // 3 + w % 3


def cap(a, b, p, q):
    through_a = exchange_price(a) + parity_radius(a, p) + parity_radius(b, q + b - 1)
    through_b = exchange_price(b) + parity_radius(b, q) + parity_radius(a, p + a - 1)
    return min(through_a, through_b) - 2


def target(n):
    return (n * n + 15) // 12


def local_saving(w):
    cost = max(min(exchange_price(k), exchange_price(w - k)) for k in range(w + 1))
    return max(2, 2 * ((w - 1) // 12), linear_radius(w) - linear_radius(w - 1) - cost)


def refined_cap(a, b, p, q):
    def offset_radius(w, sign):
        total = linear_radius(w) - local_saving(w)
        return total - (total - sign) % 2
    return min(exchange_price(a) + parity_radius(a, p) + offset_radius(b, q + b - 1),
               exchange_price(b) + parity_radius(b, q) + offset_radius(a, p + a - 1))


def two_offset_cap(a, b):
    def stable_single(w):
        return exchange_price(w) + 2 * (w % 3 != 0)
    return (linear_radius(a) - local_saving(a) + linear_radius(b) - local_saving(b)
            + stable_single(a - 1) + stable_single(b - 1))


def single_exchange(w):
    # Move the first token right across w others, then invert the path to move the last token left.
    right = [3 * j + 1 for j in range(w // 3)]
    for site in range(w - w % 3, w):
        right.append(-(min(site, w - 3) + 1))
    return undo(right)


def invert_order(order):
    result = [0] * len(order)
    for k, v in enumerate(order):
        result[v] = k
    return result


def random_linear_word(rng, width):
    return [rng.choice((-1, 1)) * rng.randrange(1, width - 2) for _ in range(rng.randrange(2, 16))]


def check_word(a, b, rng):
    bridge = single_exchange(a)
    exchange = list(range(a + 1))
    for g in bridge:
        turn(exchange, g)
    assert exchange[0] == a and len(bridge) == exchange_price(a)
    kappa = exchange[1:]
    assert sum(x > y for i, y in enumerate(kappa) for x in kappa[:i]) % 2 == 0
    left_front = random_linear_word(rng, a)
    u = invert_order(kappa)
    for g in undo(left_front):
        turn(u, g)

    front, back = random_linear_word(rng, b), random_linear_word(rng, b)
    v = [(k - 1) % b for k in range(b)]
    for g in back:
        at, sign = abs(g) - 1, 1 if g > 0 else -1
        v = [at + ((x - at - sign) % 4) if at <= x < at + 4 else x for x in v]
    for g in undo(front):
        turn(v, g)
    check((v, 1, front, back))

    n = a + b
    board = [(x + 1) % n for x in u + [a + x for x in v]]
    word = left_front + list(shifted(front, a, n)) + bridge + list(shifted(back, a + 1, n))
    for g in word:
        turn(board, g, cyclic=True)
    assert board == list(range(n))
    return len(word)


def main():
    profiles = Path(__file__).with_name("shortened_grid_profiles.txt")
    rows = [list(map(int, row.split())) for row in profiles.read_text().splitlines()]
    for w in range(9, 13):
        largest = max(row[2] for row in rows if row[0] == w)
        assert largest <= linear_radius(w) - 2
        print(f"Width {w}, one-offset radius {largest}, linear diameter {linear_radius(w)}")
    for h in range(9, 500):
        for d in (0, 1):
            a, b, n = h, h + d, 2 * h + d
            bound = max(cap(a, b, p, q) for p, q in product(range(2), repeat=2))
            saving = 1 if d else (2, 0, 1, 1, 1, 0)[h % 6]
            assert bound == target(n) - saving
            assert cap(a + 6, b + 6, 0, 0) - cap(a, b, 1, 1) == 2 * n + 12
            assert max(refined_cap(a, b, p, q) for p, q in product(range(2), repeat=2)) <= bound
            assert two_offset_cap(a, b) <= target(n) + 9
            if h >= 25:
                assert local_saving(h + 12) == local_saving(h) + 2
                assert two_offset_cap(a + 12, b + 12) - two_offset_cap(a, b) == 4 * n + 48
            if h >= 10:
                assert max(cap(a - 1, b + 1, p, q) for p, q in product(range(2), repeat=2)) <= target(n)
    rng = Random(20261123)
    trials = [(a, b) for a in range(9, 32) for b in range(9, 32)]
    trials.extend([(90, 91), (240, 240), (341, 349)])
    moves = sum(check_word(a, b, rng) for a, b in trials)
    print(f"Replayed {len(trials)} interval words with {moves:,} physical moves")


if __name__ == "__main__":
    main()
