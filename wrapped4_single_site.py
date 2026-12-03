"""Delete one labeled site from a wrapped four-cycle word and lift a child word.

A signed one-based move rotates its window left when positive. The integer t
is the displacement of the deleted label from physical site zero. Old sites are
indexed modulo m, and physical sites modulo m+1.
"""
from math import gcd, inf
import random


def embedded(m, t, i):
    return i + 1 + (i - t) // m


def turn(p, start, length, sign):
    size = len(p)
    before = [p[(start + j) % size] for j in range(length)]
    for j in range(length):
        p[(start + j) % size] = before[(j + sign) % length]


def project(m, t, move):
    """Return new cut, old window width, signed old move; width zero is idle."""
    n = m + 1
    sign = 1 if move > 0 else -1
    start = abs(move) - 1
    j = (t - start) % n
    if j < 4:
        if j == (0 if sign == 1 else 3):
            return t + 3 * sign, 0, 0
        return t - sign, 3, sign * (1 + (t - j) % m)
    old_start = (t + (start - t) % n - 1) % m
    return t, 4, sign * (1 + old_start)


def child(p, end):
    """Required old permutation if the label initially at physical zero ends at end."""
    n = len(p)
    m = n - 1
    if sorted(p) != list(range(n)) or end % n != p[0]:
        raise ValueError("Supply a permutation and an endpoint of its first label.")
    ranks = {embedded(m, end, i) % n: i for i in range(m)}
    return [ranks[p[embedded(m, 0, i) % n]] for i in range(m)]


def blocked(m, t, move):
    return 1 <= (t - (abs(move) - 1)) % m <= 3


def pivot(m, t, sign):
    return sign * (1 + (t if sign > 0 else t - 3) % (m + 1))


def lift_letter(m, t, move):
    if blocked(m, t, move):
        raise ValueError("The hole cuts this old four-window.")
    sign = 1 if move > 0 else -1
    return sign * (1 + embedded(m, t, abs(move) - 1) % (m + 1))


def monotone(m, word, end):
    """Shortest lift with a prescribed winding and only same-direction hole pivots."""
    if m < 6 or end % 3:
        raise ValueError("A pivot-only lift requires a multiple-of-three winding and m >= 6.")
    t = 0
    sign = 1 if end >= 0 else -1
    path = []
    for move in word:
        if blocked(m, t, move):
            path.append(pivot(m, t, sign))
            t += 3 * sign
            if sign * (t - end) > 0:
                return None
        path.append(lift_letter(m, t, move))
    while t != end:
        path.append(pivot(m, t, sign))
        t += 3 * sign
    return path


def cycle_minima(prices):
    """Min-plus transform by unweighted distance on the cycle, with witnesses."""
    count = len(prices)
    values = prices * 2
    source = list(range(count)) * 2
    for i in range(1, 2 * count):
        if values[i - 1] + 1 < values[i]:
            values[i], source[i] = values[i - 1] + 1, source[i - 1]
    for i in range(2 * count - 2, -1, -1):
        if values[i + 1] + 1 < values[i]:
            values[i], source[i] = values[i + 1] + 1, source[i + 1]
    for i in range(count):
        if values[i + count] < values[i]:
            values[i], source[i] = values[i + count], source[i + count]
    return values[:count], source[:count]


def cheapest_pivots(m, word, end):
    """Lift with minimum pivot cost for this word and final physical chart.

    The endpoint is considered modulo m(m+1), so extra full chart windings
    and reversals of the hole direction are allowed.
    """
    period = m * (m + 1)
    count = period // gcd(period, 3)
    if m < 6 or end % gcd(period, 3):
        raise ValueError("The specified chart is unreachable by hole pivots.")
    finish = next(u for u in range(count) if (3 * u - end) % period == 0)
    prices = [0] + [inf] * (count - 1)
    predecessors = []
    for move in word:
        prices, sources = cycle_minima(prices)
        for u in range(count):
            if blocked(m, 3 * u, move):
                prices[u] = inf
        predecessors.append(sources)
    prices, sources = cycle_minima(prices)
    u = sources[finish]
    locations = []
    for prev in reversed(predecessors):
        locations.append(u)
        u = prev[u]
    path = []
    u = 0

    def travel(to):
        nonlocal u
        forward = (to - u) % count
        sign = 1 if 2 * forward <= count else -1
        for _ in range(min(forward, count - forward)):
            path.append(pivot(m, 3 * u, sign))
            u = (u + sign) % count

    for stop, move in zip(reversed(locations), word):
        travel(stop)
        path.append(lift_letter(m, 3 * u, move))
    travel(finish)
    assert len(path) == len(word) + prices[finish]
    return path


def replay(m, path):
    physical = list(range(m + 1))
    for move in path:
        turn(physical, abs(move) - 1, 4, 1 if move > 0 else -1)
    return physical


def verify():
    rng = random.Random(216211)
    transitions = 0
    for m in range(6, 31):
        n = m + 1
        # A common shift by m*n repeats the complete physical chart.
        for t in range(m * n):
            orig = [None] * n
            orig[t % n] = m
            for i in range(m):
                orig[embedded(m, t, i) % n] = i
            seen = set()
            for start in range(n):
                for sign in (1, -1):
                    v, length, old = project(m, t, sign * (1 + start))
                    seen.add((v, length, old))
                    actual = orig.copy()
                    turn(actual, start, 4, sign)
                    ordinary = list(range(m))
                    if length:
                        turn(ordinary, abs(old) - 1, length, sign)
                    assert actual[v % n] == m
                    assert all(actual[embedded(m, v, i) % n] == x for i, x in enumerate(ordinary))
                    transitions += 1
            assert len(seen) == 2 * n

    for size in range(2, 20):
        for _ in range(100):
            data = [rng.randrange(size + 1) for _ in range(size)]
            best, source = cycle_minima(data)
            for i in range(size):
                costs = [x + min((i-j) % size, (j-i) % size) for j, x in enumerate(data)]
                assert best[i] == costs[source[i]] == min(costs)

    optimal = rays = 0
    for m in range(6, 18):
        n = m + 1
        for _ in range(70):
            old = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(rng.randrange(1, 24))]
            end = 3 * rng.randint(-m, m)
            path = cheapest_pivots(m, old, end)
            identity_from = replay(m, path)
            p = [identity_from.index(i) for i in range(n)]
            reduced = child(p, end)
            for v in old:
                turn(reduced, abs(v)-1, 4, 1 if v > 0 else -1)
            assert reduced == list(range(m)) and p[0] == end % n
            optimal += 1
            ray = monotone(m, old, end)
            step = 1 if end >= 0 else -1
            reachable = {0}
            for v in old:
                reachable = {j for j in range(abs(end)//3+1)
                             if any(i <= j for i in reachable) and not blocked(m, 3*step*j, v)}
            assert bool(reachable) == (ray is not None)
            if ray is not None:
                assert len(ray) == len(old) + abs(end)//3 and len(path) <= len(ray)
                assert replay(m, ray) == identity_from
                rays += 1
    print(f"Projected {transitions} physical transitions. Verified {optimal} optimal lifts and {rays} monotone words.")


if __name__ == "__main__":
    verify()
