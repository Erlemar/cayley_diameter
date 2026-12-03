"""Verify local costs for rotations of mixed two- and three-site reversals."""
from collections import deque
from functools import cache
from random import Random
import gzip

from verify_matching_bound import DATA, labels, turn
from verify_reversal_charts import join_regions, mirror, record_words, restore_short_reversal, toll
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_intervals import check


@cache
def adjacent_products():
    identity = tuple(range(8))
    paths = {identity: ()}
    queue = deque([identity])
    while queue:
        state = queue.popleft()
        if len(paths[state]) == 4:
            continue
        for j in range(1, 6):
            for move in (j, -j):
                other = list(state)
                turn(other, move)
                other = tuple(other)
                if other not in paths:
                    paths[other] = paths[state]+(move,)
                    queue.append(other)
    products = {}
    for delta in range(-4, 3):
        for sign in (1, -1):
            for at in range(7):
                start = at+delta
                if not 0 <= start <= 4:
                    continue
                state = list(identity)
                state[at], state[at+1] = state[at+1], state[at]
                turn(state, sign*(start+1))
                if tuple(state) in paths:
                    products[delta, sign] = at, paths[tuple(state)]
                    break
    assert len(products) == 14
    return products


def restore_adjacent(n, start, word):
    """Insert the position transposition at start into a word meeting its four-site halo."""
    if n < 8:
        raise ValueError('The product words use eight sites.')
    for i, move in enumerate(word):
        delta = (abs(move)-1-start+4) % n - 4
        if delta <= 2:
            at, path = adjacent_products()[delta, 1 if move > 0 else -1]
            return list(word[:i])+list(shifted(path, start-at, n))+list(word[i+1:])
    raise ValueError('No four-turn meets the pair or its immediate neighbors.')


def small_charts():
    charts = {}
    for e in (0, 3):
        charts['FFF', e] = ((0, 1, 2), e, [], [])
    with gzip.open(DATA, 'rt') as lines:
        for line in lines:
            sizes, value, split, *moves = line.split()
            n = sum(map(int, sizes))
            b, k = int(value), int(split)
            if k < 0 or n not in (6, 9) or b % 3 or abs(n-2*b) > 3:
                continue
            shape = ''.join('F' if s == '1' else 'S' for s in sizes)
            turns = list(map(int, moves))
            for e, p, q in ((b, turns[:k], turns[k:]), (n-b, undo(turns[k:]), undo(turns[:k]))):
                for w, j, front, back in ((shape, e, p, q), (shape[::-1], n-e, mirror(n,p), mirror(n,q))):
                    seq = [2 if c == 'S' else 1 for c in w]
                    tile = (tuple(labels(seq)), j, front, back)
                    check(tile)
                    if (w,j) not in charts or len(p)+len(q) < sum(map(len,charts[w,j][2:])):
                        charts[w,j] = tile
    return charts


def matching_costs(charts):
    def size(shape):
        return len(shape)+shape.count('S')

    @cache
    def aligned(shape):
        n = size(shape)
        if 'S' not in shape:
            return 0
        if n >= 12:
            return 3*(shape.count('S') % 2)
        b = 3*(n//6)
        best = 9*shape.count('S')
        if (shape,b) in charts and (shape,n-b) in charts:
            best = min(best, max(3*sum(map(len,charts[shape,e][2:]))-e*(n-e) for e in (b,n-b)))
        for j in range(1,len(shape)):
            if size(shape[:j])%3 == 0:
                best = min(best, aligned(shape[:j])+aligned(shape[j:]))
        for j,c in enumerate(shape):
            if c == 'S':
                best = min(best, 9+aligned(shape[:j]+'FF'+shape[j+1:]))
        return best

    def cost(shape):
        n, r = size(shape), size(shape)%3
        best = 9*shape.count('S')
        for left in range(r+1):
            end = n-(r-left)
            inside = []
            at = fee = 0
            for c in shape:
                after = at+1+(c=='S')
                if left<=at and after<=end:
                    inside.append(c)
                else:
                    fee += 9*(c=='S')
                    inside.extend('F' for i in range(at,after) if left<=i<end)
                at=after
            best=min(best, fee+aligned(''.join(inside)))
        return best
    return cost


def check_numerical_bounds(charts):
    cost = matching_costs(charts)
    @cache
    def strings(n):
        if n == 0:
            return ('',)
        return tuple(c+w for c,h in (('F',1),('S',2)) if h<=n for w in strings(n-h))
    maximum = [max(map(cost,strings(n))) for n in range(12)]
    assert maximum == [0,0,9,9,18,18,6,12,15,6,15,15]
    # For d >= 12 this difference decreases under d -> d+2.
    differences = [9*((max(3,d)+1)//2)-d*d//4 for d in range(15)]
    assert max(differences) == 25
    print('Worst matching charges for widths zero through eleven:', maximum)


def check_quota():
    checked = 0
    for n in range(12,401):
        for b in range(1,n//2+1):
            d = n-2*b
            for s in range(n%3,n+1,3):
                if s < max(3,d):
                    continue
                e = b-3*((n-s)//6)
                assert 0<=e<=s and toll(e,s-e)<=10
                if b%3 == 0 or (n-b)%3 == 0:
                    assert toll(e,s-e) == 0
                checked += 1
    return checked


def check_words(charts, reversal_tiles):
    rng = Random(103947)
    pool = [t for t in charts.values() if any(z!=i for i,z in enumerate(t[0]))]
    pool += [t for _,t in reversal_tiles]
    total_turns = restorations = 0
    for _ in range(180):
        parts = [rng.choice(pool) for _ in range(rng.randrange(2,6))]
        singletons = rng.randrange(6,20)
        slots = [None]*singletons+parts
        rng.shuffle(slots)
        n = singletons+sum(len(t[0]) for t in parts)
        b = rng.randrange((n-singletons+1)//2,n//2+1)
        coarse_quota = 3*((n-singletons)//6)
        # Balance tile quotas. Complementing a chart swaps the two halves.
        left = coarse_quota
        small = [3*(len(t[0])//6) for t in parts]
        round_up = (left-sum(small))//3
        prefix, suffix, fixed = [], [], []
        lower = b-coarse_quota
        at = 0
        for tile in slots:
            destination = prefix if lower else suffix
            if tile is None:
                destination.append(((0,), int(lower>0), [], []))
                lower -= int(lower>0)
                fixed.append(at)
                at += 1
                continue
            y, e, p, q = tile
            h = len(y)
            want = 3*(h//6)
            if h%6 and round_up:
                want += 3
                round_up -= 1
            if e != want:
                e, p, q = h-e, undo(q), undo(p)
            assert e==want
            destination.append((y,e,p,q))
            at += h
        assert round_up==0 and lower==0
        relative, e, front, back = join_regions(prefix,suffix)
        assert e==b
        path = list(front)+list(shifted(back,b,n))
        started = [(v+b)%n for v in relative]
        fee = sum(3*sum(map(len,t[2:]))-t[1]*(len(t[0])-t[1]) for t in parts)
        residual_quota=b-coarse_quota
        assert 3*len(path)<=b*(n-b)+fee+toll(residual_quota,singletons-residual_quota)
        assert [v%n for v in apply_affine(started,path)]==list(range(n))
        i = 0
        while i+1<len(fixed):
            h = rng.choice((2,3))
            if i+h<=len(fixed) and fixed[i+h-1]==fixed[i]+h-1:
                at = fixed[i]
                old = len(path)
                path = restore_adjacent(n,at,path) if h==2 else restore_short_reversal(n,at,path)
                started[at:at+h] = started[at:at+h][::-1]
                assert len(path)<=old+3
                i += h
                restorations += 1
            else:
                i += 1
        assert [v%n for v in apply_affine(started,path)]==list(range(n))
        total_turns += len(path)
    print('Mixed physical words, turns, restored reversals:',180,total_turns,restorations)


def check_adjacent_metric():
    rng = Random(294081)
    count = 0
    for _ in range(150):
        widths = [rng.choice((1,2,3)) for _ in range(rng.randrange(6,18))]
        n, s, r = sum(widths), widths.count(2), widths.count(3)
        y = labels(widths)
        assert n>=6
        for b in range(n):
            c = min(b,n-b)
            predicted = b*(n-b)+s+3*r-4*min(r,c)-2*min(s,max(0,c-r))
            x = [(v+b)%n for v in y]
            assert predicted == sum(outgoing_counts(minimum_lift(x)))
            count += 1
    return count


if __name__ == '__main__':
    _, _, reversal_tiles, _ = record_words()
    charts = small_charts()
    adjacent_products()
    check_numerical_bounds(charts)
    print('Size, width, and residual quota checks:',check_quota())
    check_words(charts,reversal_tiles)
    print('Exact circular adjacent distances:',check_adjacent_metric())
