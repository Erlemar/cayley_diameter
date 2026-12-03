"""Construct words at unbalanced offsets with arbitrarily many disjoint four-site windows."""

from collections import Counter
from itertools import combinations, permutations
from math import comb, isqrt
from random import Random

from verify_fourth_layer_parity import fourth_defect_word
from verify_small_support_geodesics import deficit
from wrapped4_general import minimum_lift, outgoing_counts, undo
from wrapped4_single_site import turn


MATCHINGS = tuple(p for p in permutations(range(8))
                  if all(p[i] != i and p[p[i]] == i for i in range(8)) and deficit(p) == 4)


def count_family(n, j, positive):
    sets, rem = divmod(n*comb(n-3*j, j), n-3*j)
    assert not rem and 4*j+8 <= n
    return len(MATCHINGS)*sets*comb(j, positive)*comb(n-4*j, 8)


def example(n, b, sites, order, starts, directions, replay=True):
    a = n-b
    assert min(a, b) >= 7 and a*b % 3 == 2
    occupied = {(s+i) % n for s in starts for i in range(4)}
    assert len(occupied) == 4*len(starts) and len(sites) == 8 and not occupied.intersection(sites)
    board = [(i+b) % n for i in range(n)]
    for i, target in enumerate(order):
        board[sites[i]] = (sites[target]+b) % n
    base_word = fourth_defect_word(board, b) if replay else ()
    moves = [d*(s+1) for d, s in zip(directions, starts, strict=True)]
    for g in moves:
        turn(board, abs(g)-1, 4, 1 if g > 0 else -1)
    q = 4+3*len(starts)
    pos = 4+len(starts)+2*directions.count(1)
    neg = 4+3*len(starts)-2*directions.count(1)
    if pos <= b and neg <= a:
        assert sum(outgoing_counts(minimum_lift(board))) == a*b-q
    if replay:
        solution = undo(moves)+list(base_word)
        assert len(solution) == (a*b-2)//3+len(starts)
        test = board.copy()
        for g in solution:
            turn(test, abs(g)-1, 4, 1 if g > 0 else -1)
        assert test == list(range(n))
    return tuple(board)


def full_21():
    n, b = 21, 8
    seen = set()
    travel = Counter()
    agreements = Counter()
    for starts in combinations(range(n), 3):
        occupied = {(s+i) % n for s in starts for i in range(4)}
        if len(occupied) != 12:
            continue
        free = sorted(set(range(n))-occupied)
        for sites in combinations(free, 8):
            for order in MATCHINGS:
                p = example(n, b, sites, order, starts, (-1,)*3)
                assert p not in seen and sum(v == (i+b) % n for i, v in enumerate(p)) == 1
                seen.add(p)
                w = sum(min((v-i) % n, (i-v) % n) for i, v in enumerate(p))
                travel[w] += 1
                agreements[max(Counter((v-i) % n for i, v in enumerate(p)).values())] += 1
    assert len(seen) == count_family(n, 3, 0) == 48510
    assert (min(travel), max(travel)) == (125, 165)
    assert agreements == {9: 2205, 10: 14700, 11: 22050, 12: 8820, 13: 735}
    print('Fully replayed 21-site boards', len(seen), 'physical turns', 37*len(seen),
          'adjacent distance 91; travel histogram', sorted(travel.items()),
          'maximum agreements histogram', sorted(agreements.items()), flush=True)
    return travel, agreements


def other_sizes():
    rng = Random(638)
    cases = turns = 0
    for n in (33, 48, 57, 60, 75, 84, 99, 120, 201):
        for j in (1, 2, 3, max(3, isqrt(n)//2)):
            # Take a width just far enough from the middle to pay for j moves.
            h = n//2
            t = isqrt(3*j)
            t += t*t < 3*j
            b = h-t
            b -= b % 3 == 0
            a = n-b
            assert min(a, b) >= 7 and a*b % 3 == 2
            assert 4+3*j <= min(a, b) and 4*j+8 <= n
            starts = list(range(0, 4*j, 4))
            for index in range(n-4*j):
                for _ in range(rng.randrange(2)):
                    k = rng.randrange(j)
                    following = starts[k+1] if k+1 < j else n
                    if starts[k]+4 < following:
                        starts[k] += 1
            offset = rng.randrange(n)
            starts = [(s+offset) % n for s in starts]
            occupied = {(s+i) % n for s in starts for i in range(4)}
            for order in MATCHINGS:
                sites = sorted(rng.sample(sorted(set(range(n))-occupied), 8))
                directions = [rng.choice((-1, 1)) for _ in starts]
                example(n, b, sites, order, starts, directions)
                cost = (a*b-2)//3+j
                assert cost <= (n*n//4+4)//3
                cases += 1
                turns += cost
    print('Additional even and odd size replays', cases, 'turns', turns, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    assert len(MATCHINGS) == 14
    full_21()
    other_sizes()
