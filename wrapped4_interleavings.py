"""Route between two interleavings of the same two ordered lists on a line.

An adjacent crossing is a cell of a skew diagram. A rectangular group of
crossings swaps two contiguous blocks. All emitted words fix borrowed sites
in a host line of length at least twelve.
"""

from functools import cache
from itertools import product
from random import Random

from verify_rectangle_insertions import toll
from wrapped4_bridge import rotate_linear
from wrapped4_runs import rectangle
from wrapped4_uniform_bridges import complement, physical_action


def zero_sites(word):
    return [i for i, symbol in enumerate(word) if symbol == '0']


def pieces(source, target):
    if len(source) != len(target) or source.count('0') != target.count('0'):
        raise ValueError('The interleavings must have equal color counts')
    if (set(source) | set(target)) - {'0', '1'}:
        raise ValueError('Expected binary strings')
    first = balance = 0
    for i, (left, right) in enumerate(zip(source, target)):
        balance += int(right == '0') - int(left == '0')
        if balance == 0:
            s, t = source[first:i+1], target[first:i+1]
            if s[0] == '0':
                s, t = complement(s), complement(t)
            if s != t:
                yield first, s, t
            first = i + 1


@cache
def best_step(source, target):
    """Minimum sum of rectangle tolls and a first step on a comparable pair."""
    if source == target:
        return 0, None
    target_sites = zero_sites(target)
    rank = 0
    best = None
    for j in range(1, len(source)):
        rank += int(source[j-1] == '0')
        if source[j-1:j+1] != '10':
            continue
        ones = j - (source.rfind('0', 0, j) + 1)
        last = source.find('1', j)
        available = ones
        for b in range(1, (len(source) if last < 0 else last)-j+1):
            available = min(available, j+b-1-target_sites[rank+b-1])
            for a in range(1, available+1):
                after = source[:j-a] + '0'*b + '1'*a + source[j+b:]
                price = toll(a,b) + best_step(after,target)[0]
                if best is None or price < best[0]:
                    best = price, (j-a, a, b, after)
    assert best is not None
    return best


def route(source, target, start=0):
    if start < 0:
        raise ValueError('The start must be nonnegative')
    moves = []
    price = 0
    for offset, s, t in pieces(source, target):
        price += best_step(s,t)[0]
        while s != t:
            at, a, b, after = best_step(s,t)[1]
            moves.extend(rectangle(a, b, start+offset+at))
            s = after
    return moves, price


def cells(source, target):
    rows = zip(zero_sites(source), zero_sites(target))
    return frozenset((rank, col) for rank, (a,b) in enumerate(rows)
                     for col in range(b-rank, a-rank))


@cache
def tileable(region):
    """Independent exact-cover check, using only horizontal and vertical bars."""
    if not region:
        return True
    if len(region) % 3:
        return False
    row, col = min(region)
    for dr, dc in ((1,0), (0,1)):
        bar = {(row+i*dr,col+i*dc) for i in range(3)}
        if bar <= region and tileable(region-bar):
            return True
    return False


def position_action(source, target):
    destinations = {c:iter([i for i,b in enumerate(target) if b == c]) for c in '01'}
    return [next(destinations[b]) for b in source]


def verify_separated():
    source, target = '1100010', '0100011'
    x = position_action(source, target)
    word = (2, 1, -4, -2)
    assert x == [1,5,0,2,3,6,4] and not tileable(cells(source,target))
    rng = Random(351197)
    for copies in range(1,65):
        state, moves = [], []
        for _ in range(copies):
            start = len(state)
            state.extend(start+i for i in x)
            moves.extend((1 if g > 0 else -1)*(start+abs(g)) for g in word)
            state.extend(range(start+7,start+7+rng.randrange(3,11)))
        assert physical_action(state,moves) == list(range(len(state)))
        assert len(moves) == 4*copies
    print('Replayed the exact four-turn construction on 64 separated unions.')


def verify():
    checked = perfect = turns = 0
    for n in range(10):
        groups = [[] for _ in range(n+1)]
        for v in product('01', repeat=n):
            groups[v.count('0')].append(''.join(v))
        for group in groups:
            for source in group:
                for target in group:
                    diagrams = [cells(s,t) for _,s,t in pieces(source,target)]
                    labeled = position_action(source, target)
                    area = sum(x > y for i,x in enumerate(labeled) for y in labeled[i+1:])
                    assert area == sum(map(len,diagrams))
                    start = checked % (13-n)
                    word, price = route(source,target,start)
                    assert (price == 0) == all(map(tileable,diagrams))
                    assert 3*len(word) <= area+price
                    host = list(range(12))
                    host[start:start+n] = [start+i for i in labeled]
                    for g in word:
                        assert 1 <= abs(g) <= 9
                        rotate_linear(host,g)
                    assert host == list(range(12))
                    checked += 1
                    perfect += price == 0
                    turns += len(word)
    print(f'{checked:,} interleaving pairs checked by exact cover and labeled replay, '
          f'{perfect:,} perfect and {turns:,} turns.')


if __name__ == '__main__':
    verify()
    verify_separated()
