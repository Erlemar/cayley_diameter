"""Check high-travel lifts, the clean-seam alternative and its sharp examples."""

from collections import Counter
from itertools import permutations
from math import comb
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_single_site import turn


def check(board):
    n = len(board)
    h = n//2
    u = [(x-i) % n-h for i, x in enumerate(board)]
    deficit = n*h-sum(min((x-i) % n, (i-x) % n) for i, x in enumerate(board))
    assert sum(max(-v, 0, v-1) for v in u) == deficit
    if deficit >= 2*n:
        return None
    k, rem = divmod(sum(u), n)
    assert not rem and -1 <= k <= 2
    if k > 0:
        board = tuple(-board[-i] % n for i in range(n))
        u = [1-u[-i] for i in range(n)]
        k = 1-k
    v = [x-k for x in u]
    r = h+k
    assert -1 <= k <= 0 and sum(v) == 0
    assert all((i+r+x) % n == board[i] for i, x in enumerate(v))
    plus, minus = [0]*n, [0]*n
    for i, length in enumerate(v):
        for j in range(i, i+length):
            plus[j % n] += 1
        for j in range(i+length, i):
            minus[j % n] += 1
    a = sum(x for x in v if x > 0)
    s = sum(max(0, x-1) for x in v)
    assert plus == minus and sum(plus) == a
    assert deficit == (a+s if k == 0 else n+sum(max(0, 2*x-3) for x in v))
    clean = [j for j, crosses in enumerate(plus) if not crosses]
    if clean:
        for seam in clean:
            start = seam+1
            assert all(0 <= (i-start) % n+x < n for i, x in enumerate(v))
        if deficit <= h:
            assert k == 0
            start = clean[0]+1
            relative = [i+v[(i+start) % n] for i in range(n)]
            inv = sum(left > right for i, left in enumerate(relative) for right in relative[i+1:])
            adjacent = sum(outgoing_counts(minimum_lift(board)))
            assert adjacent == h*(h+1)-2*a+inv
            equality = adjacent == h*(h+1)-deficit
            assert equality == (max(v) <= 1)
            if equality:
                for i, x in enumerate(v):
                    if x == 1:
                        continue
                    j = 0
                    while v[(i-j-1) % n] == 1:
                        j += 1
                    assert x == -j
            return deficit, len(clean), a, equality
    else:
        changes = sum(board[i] != (i+r+1) % n for i in range(n))
        assert changes <= 2*(deficit-n)-(3 if k == 0 else 1)*(a-n)
        if a == n:
            for sign in (1, -1):
                source = [i for i, x in enumerate(v) if sign*x > 0]
                assert all((i+v[i]) % n == source[(idx+sign) % len(source)]
                           for idx, i in enumerate(source))
    return deficit, len(clean), a, False


def sharp(d, blocks):
    n = d*blocks
    h = n//2
    negative = list(range(0, n, d))
    positive = [i for i in range(n) if i % d]
    board = [0]*n
    for group, step in ((negative, -1), (positive, 1)):
        for j, i in enumerate(group):
            board[i] = (group[(j+step) % len(group)]+h) % n
    assert check(board) == (n+blocks, 0, n, False)
    freq = Counter((x-i) % n for i, x in enumerate(board))
    assert n-max(freq.values()) == 2*blocks


def even_controls(n):
    h = n//2
    minima = {}
    for board in permutations(range(n)):
        v = [(x-i) % n-h for i, x in enumerate(board)]
        deficit = sum(map(abs, v))
        assert deficit == n*h-sum(min((x-i) % n, (i-x) % n) for i, x in enumerate(board))
        assert deficit % 2 == 0
        if deficit >= n:
            continue
        assert sum(v) == 0
        crossed = {j % n for i, length in enumerate(v) for j in range(min(i, i+length), max(i, i+length))}
        assert len(crossed) <= deficit//2
        start = next(j+1 for j in range(n) if j not in crossed)
        relative = [i+v[(start+i) % n] for i in range(n)]
        assert sorted(relative) == list(range(n))
        inv = sum(x > y for i, x in enumerate(relative) for y in relative[i+1:])
        adjacent = sum(outgoing_counts(minimum_lift(board)))
        assert adjacent == h*h-deficit+inv
        has_triple = any(any(x > y for x in relative[:i]) and any(y > z for z in relative[i+1:])
                         for i, y in enumerate(relative))
        assert (adjacent == h*h-deficit//2) == (not has_triple)
        minima[deficit] = min(minima.get(deficit, h*h), adjacent)
    assert minima == {2*a: h*h-a for a in range(h)}
    print('Even minima', n, sorted(minima.items()), flush=True)


def seven_controls():
    rng = Random(641)
    kinds = Counter()
    for n in (21, 23, 25, 27, 29, 33, 45, 69, 73, 101):
        for trial in range(120):
            chosen = set(rng.sample(range(n), 7))
            if trial % 3 == 0:
                start = rng.randrange(n)
                chosen = {(start+j) % n for j in range(3)}
                chosen.update(rng.sample(sorted(set(range(n))-chosen), 4))
            lengths = {}
            relative = [(i+1) % n for i in range(n)]
            for i in set(range(n))-chosen:
                run = 0
                while (i-run-1) % n in chosen:
                    run += 1
                relative[i] = (i-run) % n
                lengths[i] = run
            h = n//2
            board = [(v+h) % n for v in relative]
            assert check(board)[3]
            last = max(lengths, key=lengths.get)
            longest = lengths[last]
            assert sum(outgoing_counts(minimum_lift(relative))) == 7
            if longest >= 2:
                # The last entry crosses three predecessors to its left.
                turn(relative, (last-3) % n, 4, -1)
                remaining = 4 if longest >= 3 else 6
                assert sum(outgoing_counts(minimum_lift(relative))) == remaining
                if remaining == 4:
                    changed = [(v+h) % n for v in relative]
                    assert sum(outgoing_counts(minimum_lift(changed))) == h*(h+1)-4
            kinds[min(longest, 3)] += 1
    assert sum(kinds.values()) == 1200 and set(kinds) == {1, 2, 3}
    print('Seven-deficit reductions', dict(sorted(kinds.items())), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for n in (5, 7, 9):
        count, extremal = Counter(), Counter()
        for p in permutations(range(n)):
            result = check(p)
            if result is not None:
                count['clean' if result[1] else 'all crossed'] += 1
                if result[3]:
                    extremal[result[0]] += 1
        assert extremal == {e: 2*comb(n, e)-(n if e == n//2 else 0)
                            for e in range(n//2+1)}
        print(n, dict(count), 'equality rows', sorted(extremal.items()), flush=True)
    for d in range(3, 20, 2):
        for blocks in range(3, 18, 2):
            sharp(d, blocks)
    print('Sharp all-crossed examples', 72, flush=True)
    for n in (4, 6, 8):
        even_controls(n)
    seven_controls()
