"""Sort a rotation of an arbitrary permutation of intact triples with stationary gaps."""
from itertools import permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, target, undo
from wrapped4_rotation_words import rotation_word
from wrapped4_runs import rectangle
from wrapped4_threaded_rectangles import exchange_through_triples, reorder_triples


def toll(a, b):
    return 3*len(rectangle(a, b, 0))-a*b if a and b else 0


def physical_input(starts, g, n):
    sigma = list(range(n))
    for i, j in enumerate(g):
        for k in range(3):
            sigma[starts[i]+k] = starts[j]+k
    return sigma


def ordinary(starts, g, sigma, b):
    n = len(sigma)
    heads = dict(zip(starts, g))
    packets, singles, lower = [], [], set()
    i = 0
    while i < n:
        if i in heads:
            p = tuple(sigma[i:i+3])
            if p[0] > i:
                lower.add(p)
        else:
            p = (i,)
            singles.append(p)
        packets.append(p)
        i += len(p)
    e = b-3*len(lower)
    assert 0 <= e <= len(singles)
    lower.update(singles[:e])
    rear = sorted(packets)
    lo = [p for p in rear if p in lower]
    hi = [p for p in packets if p not in lower]
    first = reorder_triples(packets.copy(), lo+hi)
    last, _ = exchange_through_triples(rear, hi+lo, singles[:e], singles[e:])
    return first+list(shifted(undo(last), b, n))


def inverted_exchange(packets, a, b, origin, n):
    """Lift one reduced rectangle of the distinguished labels through intervening triples."""
    if not a or not b:
        return []
    i, k, j = packets.index(a[0]), packets.index(a[-1])+1, packets.index(b[-1])+1
    segment = packets[i:j]
    bound = min(p[0] for p in a)
    assert max(p[-1] for p in b) < bound
    left, right = packets[i:k], packets[k:j]
    low = lambda p: p[-1] < bound
    stay_left = [p for p in left if low(p)]
    go_right = [p for p in left if not low(p)]
    go_left = [p for p in right if low(p)]
    stay_right = [p for p in right if not low(p)]
    at = origin+sum(map(len, packets[:i]))
    out = list(shifted(reorder_triples(segment, stay_left+go_right+go_left+stay_right), at, n))
    m, k = sum(map(len, go_right)), sum(map(len, go_left))
    out.extend(shifted(rectangle(m, k, 0), at+sum(map(len, stay_left)), n))
    packets[i:j] = stay_left+go_left+go_right+stay_right
    return out


def finish(packets, origin, n):
    """Bubble the remaining affine packet inversions with a three-divisible side."""
    word = []
    while True:
        at = origin
        for j in range(len(packets)-1):
            x, y = packets[j:j+2]
            if x[0] > y[0]:
                assert x[0] > y[-1] and (len(x) == 3 or len(y) == 3)
                word.extend(shifted(rectangle(len(x), len(y), 0), at, n))
                packets[j:j+2] = y, x
                break
            at += len(x)
        else:
            if packets[-1][-1] < packets[0][0]+n:
                assert [v for p in packets for v in p] == list(range(origin, origin+n))
                return word
            first = packets.pop(0)
            packets.append(tuple(v+n for v in first))
            origin += len(first)


def sorting_word(starts, g, n, b):
    """The input sends the triple at starts[i] to starts[g[i]], then adds b to every label."""
    assert sorted(g) == list(range(len(g))) and starts == sorted(starts)
    assert all(0 <= i <= n-3 for i in starts) and all(j-i >= 3 for i, j in zip(starts, starts[1:]))
    sigma = physical_input(starts, g, n)
    active = [i for i, j in enumerate(g) if i != j]
    if not active:
        return list(rotation_word(n, b)), 'rotation'
    renumber = {v: j for j, v in enumerate(active)}
    starts, g = [starts[i] for i in active], [renumber[g[i]] for i in active]
    moving = {s+k for s in starts for k in range(3)}
    fixed = [i for i in range(n) if i not in moving]
    ds = [(starts[j]-s) % n for s, j in zip(starts, g)]
    for i in sorted(range(len(g)), key=ds.__getitem__, reverse=True)[:sum(ds)//n]:
        ds[i] -= n
    positives = 3*sum(d > 0 for d in ds)
    if positives <= b <= positives+len(fixed):
        return ordinary(starts, g, sigma, b), 'stationary'
    unrotated = [0]*n
    for s, d in zip(starts, ds):
        unrotated[s:s+3] = [d]*3
    lowered = set(sorted(range(n), key=lambda i: (-unrotated[i], i))[:b])
    lift = [i+d+b-n*(i in lowered) for i, d in enumerate(unrotated)]
    assert len({lift[i]-i for i in fixed}) <= 1
    partial = [(s, sum(i in lowered for i in range(s, s+3))) for s in starts
               if 0 < sum(i in lowered for i in range(s, s+3)) < 3]
    assert len(partial) <= 1
    origin = partial[0][0]+partial[0][1] if partial else 0
    first = origin
    packets, singles = [], []
    heads = set(starts)
    while first < origin+n:
        s = first % n
        width = 3 if s in heads else 1
        if partial:
            head, r = partial[0]
            if s == head:
                width = r
            elif s == origin:
                width = 3-r
        p = tuple(target(lift, first+k) for k in range(width))
        assert p == tuple(range(p[0], p[0]+width))
        packets.append(p)
        if s not in moving:
            singles.append(p)
        first += width
    assert first == origin+n
    word = []
    if partial:
        high, low = packets[0], packets[-1]
        assert low[-1]+1 == high[0]
        left = [x for x in singles if x[0] < low[0]]
        right = [x for x in singles if x[0] > high[-1]]
        assert singles == left+right
        a, h = len(low), len(high)
        j, k = len(left), len(right)
        if toll(h, j)+toll(h+k, a) <= toll(k, a)+toll(h, j+a):
            plan = [([high], left), ([high]+right, [low])]
        else:
            plan = [(right, [low]), ([high], left+[low])]
        for x, y in plan:
            word.extend(inverted_exchange(packets, x, y, origin, n))
    word.extend(finish(packets, origin, n))
    return word, 'partial' if partial else 'whole'


def check_word(starts, g, n, b):
    sigma = physical_input(starts, g, n)
    physical = [(v+b) % n for v in sigma]
    lift = minimum_lift(physical)
    area = sum(outgoing_counts(lift))
    word, kind = sorting_word(starts, g, n, b)
    for move in word:
        start = abs(move)-1
        ix = [(start+j) % n for j in range(4)]
        before = [physical[i] for i in ix]
        d = 1 if move > 0 else -1
        for j, i in enumerate(ix):
            physical[i] = before[(j+d) % 4]
    assert physical == list(range(n))
    excess = 3*len(word)-area
    assert excess <= {'rotation': 10, 'stationary': 14, 'whole': 0, 'partial': 12}[kind]
    cap = (n*n//4+4)//3
    if len(word) > cap:
        a = max(y-i for i, y in enumerate(lift))
        assert n <= 20 or a*(n-a)-area <= 5 or sum(i != j for i,j in enumerate(g)) <= 2
    return kind, len(word), len(word) > cap


def main():
    for r in (1, 2):
        for j in range(30):
            for k in range(30):
                h = 3-r
                v = min(toll(h, j)+toll(h+k, r), toll(k, r)+toll(h, j+r))
                assert v <= 12 and (v <= 10 or (j+k) % 3 == 0)
    rng = Random(81492)
    tested = total = partial = fallback = 0
    for m in range(2, 12):
        orders = list(permutations(range(m))) if m <= 4 else [rng.sample(range(m), m) for _ in range(25)]
        for g in orders:
            for _ in range(3):
                n, starts = 0, []
                for i in range(m):
                    starts.append(n)
                    n += 3+rng.randrange(5)
                if n < 9 or n == 10:
                    continue
                offsets = range(n) if m <= 4 else {0, 1, n//2, n//2+1, n-1, rng.randrange(n)}
                for b in offsets:
                    kind, length, extra = check_word(starts, g, n, b)
                    tested += 1
                    partial += kind == 'partial'
                    total += length
                    fallback += extra
    assert partial
    print(f'{tested} words, {total} turns, {partial} split packets, {fallback} invocations of a separate cap theorem')


if __name__ == '__main__':
    main()
