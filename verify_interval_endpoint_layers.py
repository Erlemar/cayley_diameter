"""Check the fixed-offset interval construction (496)--(498) on labeled permutations."""
from itertools import permutations
from math import comb
from random import Random

from verify_shifted_endpoints import dual
from verify_triple_tiles import turn
from wrapped4_runs import rectangle


def inversions(values):
    return sum(x > y for i, x in enumerate(values) for y in values[i + 1:])


def stable_gather(source, start, wanted, verify_moves):
    order = list(source)
    area = moves = 0
    for offset, label in enumerate(wanted, start):
        site = order.index(label)
        width = site - offset
        if width == 0:
            continue
        assert width > 0
        desired = order.copy()
        desired.insert(offset, desired.pop(site))
        if verify_moves:
            word = rectangle(width, 1, offset)
            assert 3 * len(word) <= width + 14
            for m in word:
                assert abs(m) <= len(order) - 3
                turn(order, m)
            assert order == desired
            moves += len(word)
        else:
            order = desired
        area += width
    return tuple(order), area, moves


def extract(u, e, verify_moves):
    w = len(u)
    target = tuple((i - e) % w for i in range(w))
    a = set(u[:e])
    b = set(target[:e])
    q = [v for v in target[:e] if v not in a]
    source, front, first_moves = stable_gather(u, e, q, verify_moves)
    dest, back, last_moves = stable_gather(target, 0, u[:e], verify_moves)
    m = e + len(q)
    assert source[:m] == dest[:m] and sorted(source[m:]) == list(dest[m:])
    assert front + back == inversions([target.index(v) for v in u]) - inversions(source[m:])
    return front + back, len(q), first_moves + last_moves


def check(u, e, verify_moves=False):
    w = len(u)
    j, r, moves = extract(u, e, verify_moves)
    other, r2, more = extract(dual(u), e, verify_moves)
    assert r == r2
    a = set(u[:e])
    b = set(range(w - e, w))
    t, c = e - r, w - e - r
    groups = [a & b, a - b, b - a]
    internal = sum(inversions([x for x in u if x in group]) for group in groups)
    assert j + other == 2 * (r*c + t*r + r*r + internal)
    assert comb(c, 2) + min(j, other) <= comb(w, 2) - e * (w - e) + r*r
    return moves + more


def offset_bound(n, s):
    h, d = divmod(n, 2)
    j, k = s // 2, (s + 1) // 2
    assert h >= max(12, 2*j+6) and h + d >= max(12, 2*k+6)
    def excess(a, b):
        return 0 if not a or not b else (4 if min(a, b) >= 2 else 14)
    toll = excess(h-j, k) + excess(h+d-k, j)
    return (n*n//4 - h + j*j+k*k + (1-d)*(s%2) + 28*s + 6 + toll)//3


def main():
    small = cases = moves = 0
    for w in range(1, 9):
        for u in permutations(range(w)):
            for e in range(w // 2 + 1):
                check(u, e)
                small += 1
    rng = Random(20261123)
    for w in range(12, 73):
        for _ in range(10):
            u = tuple(rng.sample(range(w), w))
            moves += check(u, rng.randrange((w-6)//2+1), True)
            cases += 1
    for s in range(15):
        assert offset_bound(1000, s) <= 83334
    assert offset_bound(1000, 14) == 83334
    print(f'Verified the inversion calculation in {small:,} small cases and replayed '
          f'{moves:,} endpoint-placement moves on {cases} larger orders.')
    print('Every balanced interval shift from 0 through 14 on 1,000 sites meets 83,334.')


if __name__ == '__main__':
    main()
