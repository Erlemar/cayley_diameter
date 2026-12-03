"""Exact circular four-turn distances for reversed blocks with runs of fixed sites."""

from random import Random

from verify_layered_half_turns import layered_chart, matching
from verify_triple_tiles import turn
from wrapped4_blocks import exchange
from wrapped4_general import undo
from wrapped4_intervals import check, concatenate, insert_many
from wrapped4_runs import rectangle


def with_end_run(base, u, v):
    """Append u+v fixed sites at the prescribed outer seam and raise the quota by u."""
    if min(u, v) < 0:
        raise ValueError('Both band widths must be nonnegative.')
    if u+v == 0:
        return base
    chart = concatenate((base, (tuple(range(u+v)), u, (), ())))
    p, offset, front, back = chart
    if u and v:
        # Padding may borrow sites just to the left. Its net action fixes them.
        back.extend(rectangle(v, u, len(base[0])))
    return p, offset, front, back


def fixed_run_chart(arms, runs, u, v):
    """runs contains (old gap, fixed length, quota) with triple-divisible bands."""
    if not arms or any(a <= 0 or a % 6 for a in arms):
        raise ValueError('Each reversed block must have positive length divisible by twelve.')
    base, start = layered_chart(arms)
    p, h, word, _ = base
    assert start == 0 and 6*len(word) == h*(h-1)
    names = [min(i, mate) for i, mate in enumerate(p)]
    for move in word:
        turn(names, move)
    assert names[:h] == names[h:]
    pieces = []
    for d, s, e in runs:
        if not (0 <= d < 2*h and s > 0 and 0 <= e <= s and s % 3 == e % 3 == 0):
            raise ValueError('The inserted run needs a valid cut and two triple-divisible bands.')
        back = list(exchange(0, s-e, e, s))
        pieces.append((d, (tuple(range(s)), e, (), back)))
    base = insert_many((p, h, word, undo(word)), pieces)
    return with_end_run(base, u, v)


def toll(u, v):
    if u*v % 3 == 0:
        return 0
    if u == v == 1:
        return 14
    return 2*((u*v) % 3)+6*int(min(u, v) == 1)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(632)
    replays = moves = equalities = singletons = 0
    for i in range(420):
        arms = [(6,), (6, 6), (12, 6), (6, 12, 6), (18,)][i % 5]
        h = sum(arms)
        cuts = rng.sample(range(2*h), rng.randrange(5))
        runs = []
        for d in cuts:
            thirds = rng.randrange(1, 5)
            runs.append((d, 3*thirds, 3*rng.randrange(thirds+1)))
        u, v = (i//10) % 10, i % 10
        tile = fixed_run_chart(arms, runs, u, v)
        p, b, front, back = tile
        n = len(p)
        assert b == h+u+sum(e for _, _, e in runs)
        assert n == 2*h+u+v+sum(s for _, s, _ in runs)
        assert all(p[p[j]] == j for j in range(n)) and sum(p[j] != j for j in range(n)) == 2*h
        # Construct the embedded matching directly from its original labels.
        positions = [j+sum(s for d, s, _ in runs if d <= j) for j in range(2*h)]
        expected = list(range(n))
        for j, mate in enumerate(matching(arms)):
            expected[positions[j]] = positions[mate]
        assert tuple(expected) == p
        distance = len(front)+len(back)
        adjacent = b*(n-b)-h
        assert 3*distance == adjacent+toll(u, v)
        if min(u, v) >= 2 or u*v % 3 == 0:
            assert distance == adjacent//3+adjacent % 3
            equalities += 1
        if h >= 12:
            assert distance <= (n*n+15)//12
        check(tile)
        replays += 1
        moves += distance
    for _ in range(80):
        a = [rng.randint(1, 8) for _ in range(rng.randint(1, 5))]
        a[-1] += -sum(a) % 3
        base, start = layered_chart(a)
        assert start == 0
        h = sum(a)
        for u, v in ((0, 1), (1, 0)):
            tile = with_end_run(base, u, v)
            check(tile)
            cost = len(tile[2])+len(tile[3])
            assert 3*cost <= h*(h+1)+3*((h//3) % 2)-6*sum(x//6 for x in a)
            replays += 1
            singletons += 1
            moves += cost
    print('Fixed-run physical replays', replays, 'turns', moves,
          'exact ordered-rectangle cases', equalities, 'single fixed-site checks', singletons)


if __name__ == '__main__':
    main()
