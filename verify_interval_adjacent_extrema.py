"""Verify the extremal adjacent length on interval partitions and the resulting four-turn lower bounds."""

from itertools import permutations, product

from wrapped4_general import minimum_lift, outgoing_counts


def adjacent_distance(board):
    return sum(outgoing_counts(minimum_lift(board)))


def linear_inversions(order):
    return sum(x > y for i, y in enumerate(order) for x in order[:i])


def local_score(width, threshold):
    if threshold < 0:
        return local_score(width, -threshold) + 2 * width * threshold
    return sum(min(k, threshold) for k in range(width))


def extremal_order(width, threshold):
    t = min(abs(threshold), width - 1)
    forward = list(range(t, width)) + list(range(t - 1, -1, -1))
    if threshold >= 0:
        return forward
    reverse = [0] * width
    for i, value in enumerate(forward):
        reverse[value] = i
    return reverse


def combine(orders, offset):
    size = sum(map(len, orders))
    base = 0
    board = []
    for order in orders:
        board.extend((base + value + offset) % size for value in order)
        base += len(order)
    return board


def threshold_and_maximum(widths, offset):
    n = sum(widths)
    shorter = min(offset, n - offset)
    increments = [sum(max(w - t, 0) for w in widths) - 2 * shorter
                  for t in range(1, max(widths))]
    t = sum(gain > 0 for gain in increments)
    maximum = offset * (n - offset) + sum(max(0, gain) for gain in increments)
    return (t if offset <= n // 2 else -t), maximum


def check_local():
    count = 0
    for w in range(1, 9):
        levels = range(1 - w, w)
        best = {t: -10**6 for t in levels}
        for order in permutations(range(w)):
            inv = linear_inversions(order)
            displacement = [v - i for i, v in enumerate(order)]
            for t in levels:
                value = inv - 2 * sum(max(0, d - t) for d in displacement)
                best[t] = max(best[t], value)
            count += 1
        for t in levels:
            order = extremal_order(w, t)
            attained = linear_inversions(order) - 2 * sum(max(0, v - i - t) for i, v in enumerate(order))
            assert best[t] == attained == local_score(w, t)
    return count


def partitions(n, largest):
    if n == 0:
        yield ()
    for first in range(1, min(largest, n) + 1):
        for rest in partitions(n - first, largest):
            yield (first, *rest)


def check_partition(widths):
    n = sum(widths)
    true = [[-1, -1] for _ in range(n)]
    for orders in product(*(permutations(range(w)) for w in widths)):
        for e in range(n):
            d = adjacent_distance(combine(orders, e))
            true[e][d % 2] = max(true[e][d % 2], d)
    for e, pair in enumerate(true):
        t, value = threshold_and_maximum(widths, e)
        orders = [extremal_order(w, t) for w in widths]
        assert adjacent_distance(combine(orders, e)) == value == max(pair)
        if max(widths) > 1:
            assert min(pair) == value - 1


def near_balanced(n, a, e):
    """Return an attaining order and the exact maximum for the balanced and specified near-balanced cases."""
    b, h = n - a, n // 2
    assert a == h or (n % 2 and a == h - 1)
    if n % 2 and a == h - 1 and e == 0:
        u, v = list(range(a - 1, -1, -1)), list(range(b - 1, -1, -1))
        assert adjacent_distance(combine((u, v), 0)) == h * h
        v[0], v[1] = v[1], v[0]
        order = combine((u, v), 0)
        maximum = h * h + 1
    else:
        t, maximum = threshold_and_maximum((a, b), e)
        order = combine((extremal_order(a, t), extremal_order(b, t)), e)
        assert maximum == n * n // 4 - h + min(e, n - e)
    assert adjacent_distance(order) == maximum
    return order, maximum


def parity_lower_bounds(n, a, e):
    board, high = near_balanced(n, a, e)
    at = 0 if a > 1 else a
    board[at], board[at + 1] = board[at + 1], board[at]
    assert adjacent_distance(board) == high - 1
    adjacent = [high - high % 2, high - (high + 1) % 2]
    return tuple(q // 3 + q % 3 for q in adjacent)


def main():
    checked = check_local()
    families = 0
    for n in range(3, 8):
        for widths in partitions(n, n // 2 + 1):
            check_partition(widths)
            families += 1
        if n % 2 and n >= 5:
            a = n // 2 - 1
            truth = [max(adjacent_distance(combine((u, v), e))
                         for u in permutations(range(a)) for v in permutations(range(n - a)))
                     for e in range(n)]
            assert truth == [near_balanced(n, a, e)[1] for e in range(n)]
    examples = 0
    for n in range(6, 61):
        for a in range(n // 2 - (n % 2), n // 2 + 1):
            for e in range(n):
                parity_lower_bounds(n, a, e)
                examples += 1
    print(f"{checked:,} small orders, {families} complete ordered partitions, {examples:,} extremal parity pairs")
    for a in (9, 10):
        print(f"21 sites, widths {a}+{21-a}, lower bounds (even, odd)")
        print([parity_lower_bounds(21, a, e) for e in range(11)])


if __name__ == "__main__":
    main()
