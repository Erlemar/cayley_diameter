"""Turn an increasing subsequence into a reduced sequence of stable insertions."""

from bisect import bisect_left
from itertools import combinations, permutations
from random import Random

from wrapped4_binary_excess import binary_word
from wrapped4_bridge import rotate_linear
from wrapped4_general import undo
from wrapped4_shuffles import emit_base


def insertion_word(source, target, offset=0):
    if source < target:
        return undo(insertion_word(target,source,offset))
    distance = source-target
    result = []
    while distance >= 3:
        distance -= 3
        result.append(-(offset+target+distance+1))
    if distance:
        emit_base(result,offset+target,'1'*distance+'0')
    return result


def increasing_subsequence(order):
    tails, indices = [], []
    previous = [-1]*len(order)
    for i,x in enumerate(order):
        j = bisect_left(tails,x)
        if j:
            previous[i] = indices[j-1]
        if j == len(tails):
            tails.append(x)
            indices.append(i)
        else:
            tails[j],indices[j] = x,i
    chain = set()
    i = indices[-1] if indices else -1
    while i >= 0:
        chain.add(order[i])
        i = previous[i]
    return chain


def coordinates(order, fixed, phase):
    n = len(order)
    stride = 2*n+3
    group = local = 0
    values = [0]*n
    for x in order:
        if x in fixed:
            group += 1
            local = 0
            values[x] = group*stride
        else:
            local += 1
            values[x] = group*stride+2*local+phase
    return values


def insertions(order, fixed=None):
    """Return zero-based (from, to) insertions; no ordered pair crosses twice."""
    n = len(order)
    if fixed is None:
        fixed = increasing_subsequence(order)
    if sorted(order) != list(range(n)) or [x for x in order if x in fixed] != sorted(fixed):
        raise ValueError('expected a permutation with increasing distinguished entries')
    start = coordinates(order,fixed,0)
    end = coordinates(range(n),fixed,1)
    left = [x for x in range(n) if start[x] > end[x]]
    right = [x for x in reversed(range(n)) if start[x] < end[x]]
    moves = []
    for x in left+right:
        at = sum(y < start[x] for y in start)
        start[x] = end[x]
        to = sum(y < start[x] for y in start)
        if at != to:
            moves.append((at,to))
    return moves


def gathered_word(sites, n):
    selected = set(sites)
    if len(selected) != len(sites) or not selected <= set(range(n)):
        raise ValueError('invalid requested sites')
    moves = binary_word(''.join('0' if j in selected else '1' for j in range(n)))
    ranks = {site:k for k,site in enumerate(sites)}
    for at,to in insertions([ranks[s] for s in sorted(sites)]):
        moves.extend(insertion_word(at,to))
    return moves


def verify():
    checks = 0
    for n in range(1,8):
        for p in permutations(range(n)):
            area = sum(x > y for i,x in enumerate(p) for y in p[i+1:])
            for k in range(n+1):
                for c in combinations(p,k):
                    if list(c) != sorted(c):
                        continue
                    moves = insertions(p,set(c))
                    assert len(moves) <= n-k and sum(abs(i-j) for i,j in moves) == area
                    current = list(p)
                    for i,j in moves:
                        current.insert(j,current.pop(i))
                    assert current == list(range(n))
                    checks += 1
    rng = Random(20261122)
    for _ in range(400):
        n = rng.randrange(12,95)
        sites = rng.sample(range(n),rng.randrange(n+1))
        unselected = sorted(set(range(n))-set(sites))
        current = list(range(n))
        for m in gathered_word(sites,n):
            rotate_linear(current,m)
        assert current == sites+unselected
    print('Verified',checks,'permutations with specified subsequences and 400 full ordered gathers')


if __name__ == '__main__':
    verify()
