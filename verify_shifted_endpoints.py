"""Verify the two displaced intervals in (493)--(495).

Build two_cut_census.cpp with C++17, then pass its executable as argv[1].
The three small linear distance tails are regenerated from the identity.
"""

from collections import Counter, deque
from functools import lru_cache
from math import comb
from pathlib import Path
from random import Random
import subprocess
import sys

from verify_one_offset_intervals import exchange_price, linear_radius, target
from verify_triple_tiles import turn
from wrapped4_general import shifted, undo


def inverse(order):
    result = [0] * len(order)
    for site, label in enumerate(order):
        result[label] = site
    return tuple(result)


def reflected(order):
    return tuple(len(order) - 1 - x for x in reversed(order))


def dual(order):
    return reflected(inverse(order))


def prefix_cost(p, k):
    def switched(x):
        return exchange_price(x) + 2 * (x == 1)
    return min(switched(p) + exchange_price(k - 1), switched(k) + exchange_price(p - 1))


def endpoint_bound(center, p, q):
    """Here u(0)=q and u(p)=center(0)=w-1."""
    w = len(center)
    if p == 0:
        assert q == w - 1
        return linear_radius(w - 1)
    k = center.index(q)
    pp, kk = w - 1 - q, w - 1 - center[p]
    nearest = min(p, k, pp, kk)
    stages = min((w - 6) // 6, (w - 1 - nearest) // 6)
    return min(linear_radius(w - 2) + min(prefix_cost(p, k), prefix_cost(pp, kk)),
               linear_radius(w - 1) + min(map(exchange_price, (p, k, pp, kk))),
               linear_radius(w) - 2 * stages)


def fields(w):
    yield 0, w - 1
    for p in range(1, w):
        for q in range(w - 1):
            yield p, q


def center_for(board):
    assert board[-1] == 0
    return (len(board) - 1,) + tuple(v - 1 for v in board[:-1])


def bridges(w, all_shortest):
    """Move the first token to the last site. Store a witness for each resulting order."""
    identity = tuple(range(w))
    if not all_shortest:
        board = list(identity)
        word = [3 * j + 1 for j in range((w - 1) // 3)]
        for p in range(3 * ((w - 1) // 3), w - 1):
            word.append(-(min(p, w - 4) + 1))
        for move in word:
            turn(board, move)
        return {center_for(board): tuple(word)}
    witnesses = {}
    length = exchange_price(w - 1)

    def visit(board, p, word):
        if len(word) == length:
            if p == w - 1:
                witnesses.setdefault(center_for(board), word)
            return
        for start in range(max(0, p - 3), min(w - 3, p + 1)):
            for direction in (1, -1):
                dest = start + (p - start - direction) % 4
                if w - 1 - dest > 3 * (length - len(word) - 1):
                    continue
                move = direction * (start + 1)
                child = list(board)
                turn(child, move)
                visit(child, dest, word + (move,))
    visit(identity, 0, ())
    return witnesses


@lru_cache(None)
def ordered_pair_paths(w):
    """For every placement of two tokens, store the map gathering them into positions 0,1."""
    identity = tuple(range(w))
    paths = {(0, 1): (0, identity)}
    queue = deque(paths)
    while queue:
        pair = queue.popleft()
        distance, gathering = paths[pair]
        source = inverse(gathering)
        for start in range(w - 3):
            for sign in (1, -1):
                board = list(source)
                turn(board, sign * (start + 1))
                child = board.index(0), board.index(1)
                if child not in paths:
                    paths[child] = distance + 1, inverse(board)
                    queue.append(child)
    assert len(paths) == w * (w - 1)
    return paths


def gatherings(center, p, q):
    k = center.index(q)
    paths = ordered_pair_paths(len(center))
    for before, after in (((0, p), (k, 0)), ((p, 0), (0, k))):
        first, source_map = paths[before]
        last, target_map = paths[after]
        yield first + last, source_map, tuple(center[j] for j in target_map)


def distance_tail(executable, w):
    diameter = linear_radius(w)
    output = subprocess.run([executable, str(w), '0', '--tail', str(diameter - 2)],
                            capture_output=True, text=True, check=True).stdout
    tail = {}
    for line in output.splitlines():
        if line.startswith('order '):
            price, *order = map(int, line.split()[1:])
            tail[tuple(order)] = price
    assert Counter(tail.values())[diameter] == {9: 8, 10: 9, 11: 55}[w]
    return tail


def first_exceptions(w, centers, budget, p, q, tail):
    choices = []
    for center in centers:
        for flip, t, pp, qq in ((False, center, p, q), (True, dual(center), w - 1 - q, w - 1 - p)):
            for toll, source_map, dest in gatherings(t, pp, qq):
                choices.append((toll, source_map, dest, flip))
    toll, source_map, dest, flip = min(choices, key=lambda x: x[0])
    threshold = budget - toll
    assert threshold >= linear_radius(w - 2) - 3
    for residual, distance in tail.items():
        if distance > threshold:
            gathered = dest[:2] + tuple(dest[2 + i] for i in residual)
            u = [0] * w
            for i, j in enumerate(source_map):
                u[j] = gathered[i]
            u = dual(u) if flip else tuple(u)
            assert u[0] == q and u[p] == w - 1
            yield u


def exact_pair_test(u, center, budget, tail):
    w = len(u)
    p = u.index(center[0])
    if p == 0:
        return linear_radius(w - 1) <= budget
    for toll, source_map, dest in gatherings(center, p, u[0]):
        threshold = budget - toll
        if threshold < linear_radius(w - 2) - 3:
            continue
        assert tuple(u[j] for j in source_map[:2]) == dest[:2]
        residual = tuple(dest.index(u[j]) - 2 for j in source_map[2:])
        if tail.get(residual, linear_radius(w - 2) - 3) <= threshold:
            return True
    return False


def covered(u, centers, budget, tail):
    for center in centers:
        for view in (lambda x: x, dual, reflected, inverse):
            if exact_pair_test(view(u), view(center), budget, tail):
                return True
    return False


def finite_width(w, executable):
    centers = bridges(w, all_shortest=w <= 18)
    budget = target(2 * w) // 2 - exchange_price(w - 1)
    hard = [(p, q) for p, q in fields(w) if all(endpoint_bound(t, p, q) > budget for t in centers)]
    total = extra = 0
    if hard:
        assert w in (11, 12, 13)
        tail = distance_tail(executable, w - 2)
        for p, q in hard:
            for u in first_exceptions(w, centers, budget, p, q, tail):
                total += 1
                if covered(u, centers, budget, tail):
                    continue
                extra += 1
                child = list(u)
                turn(child, 1)
                assert covered(tuple(child), centers, budget - 1, tail)
    if w <= 18:
        print(f'Width {w}, centers {len(centers)}, endpoint classes {len(hard)}, '
              f'residual orders {total}, one initial turn {extra}')
    return centers


def physical_bridge(left, right):
    a, b = len(left[0]), len(right[0])
    n = a + b
    x = [(v + 2) % n for v in list(left[0]) + [a + v for v in right[0]]]
    word = list(shifted(undo(left[1]), 1, n)) + list(shifted(undo(right[1]), a + 1, n))
    for m in word:
        turn(x, m, cyclic=True)
    assert x == list(range(n)) and len(word) == exchange_price(a - 1) + exchange_price(b - 1)
    return len(word)


def thousand_site_example():
    w = 500
    center = next(iter(bridges(w, False)))
    rotation = tuple((i - 1) % w for i in range(w))
    costs = [max(endpoint_bound(t, p, q) for p, q in fields(w)) for t in (center, rotation)]
    assert costs == [41420, 41420]
    assert 2 * (costs[0] + exchange_price(w - 1)) == 83174

    def one_shift(p, q):
        direct = linear_radius(w)
        shifted_cost = costs[1]
        return (exchange_price(w) + direct - (direct - p) % 2
                + shifted_cost - (shifted_cost - q - w + 1) % 2)
    assert max(min(one_shift(p, q), one_shift(q, p)) for p in (0, 1) for q in (0, 1)) == 83171


def aligned_witnesses():
    for n in range(12, 602):
        widths = [n//2, n-n//2]
        counts = [comb(w, 2) for w in widths]
        target_cost = sum(map(linear_radius, widths))
        u = [list(reversed(range(w))) for w in widths]
        for i, c in enumerate(counts):
            if c % 3 == 0:
                u[i][0], u[i][1] = u[i][1], u[i][0]
        change = next((i for i, c in enumerate(counts) if c % 3 == 0), 0)
        for bit in (0, 1):
            if bit:
                u[change][0], u[change][1] = u[change][1], u[change][0]
            inversions = [sum(x > y for j, x in enumerate(v) for y in v[j+1:]) for v in u]
            displacement = [v-i for order in u for i, v in enumerate(order)]
            assert max(displacement)-min(displacement) < n
            remainder = 3*(target_cost-bit)-sum(inversions)
            assert remainder % 2 == 0
            if bit:
                assert remainder < 6
            elif 1 in [c % 3 for c in counts]:
                assert remainder < 6 or (remainder == 6 and all(c % 3 for c in inversions))
            else:
                assert remainder == 8


def main():
    if len(sys.argv) != 2:
        raise SystemExit('Pass the compiled two_cut_census executable.')
    executable = str(Path(sys.argv[1]).resolve())
    centers = {w: list(finite_width(w, executable).items()) for w in range(11, 46)}
    # At ten the stable three-turn bridge and the certified one-offset price 13 suffice.
    rows = Path(__file__).with_name('shortened_grid_profiles.txt').read_text().splitlines()
    assert max(int(r.split()[2]) for r in rows if r.startswith('10 ')) + 3 <= target(20) // 2
    for w in range(10, 100):
        assert target(2*w)//2 + target(2*w+2)//2 <= target(2*w+1)
    rng = Random(20261123)
    words = []
    for w in range(11, 45):
        for left in centers[w]:
            words.append(physical_bridge(left, rng.choice(centers[w])))
            words.append(physical_bridge(left, rng.choice(centers[w+1])))
    print(f'Replayed {len(words)} physical bridges using {sum(words):,} moves.')
    thousand_site_example()
    aligned_witnesses()


if __name__ == '__main__':
    main()
