"""Check adjacent-source rewards and opposite fixed colors on nested reciprocal chords."""
from itertools import permutations
from random import Random

from verify_guarded_charts import chart_depths, defect, recut
from verify_matching_starts import noncrossing
from verify_reciprocal_comparisons import features


def stacked(order):
    """(outer opening, inner opening, inner closing, outer closing) in one linear cut."""
    moved = [i for i, v in enumerate(order) if v != i]
    consecutive = set(zip(moved, moved[1:]))
    return [(a, b, c, d) for a, b in consecutive
            if b < (c := order[b]) < (d := order[a]) and (c, d) in consecutive
            and order[c] == b and order[d] == a]


def inspect(order):
    moved, gaps, _, h, z = features(order)
    if not moved:
        return 0, 0, 0
    n, m = len(order), len(moved)
    q = defect(order)
    f = n-m
    empty = sum(not g for g in gaps)
    edges = sum(max(0,len(g)-1) for g in gaps)
    if q <= 2*n/5:
        # Spare numerator in the clipped quota estimate, without the Y,V terms.
        slack2 = h*(empty+2*edges+2*h+6*z)+4*(f-h)*z
        assert slack2 >= 2*(2*q-m)**2
    pos = {v: i for i, v in enumerate(moved)}
    colors = [j % 2 for j in range(m)]
    layers = stacked(order)
    for a, b, c, d in layers:
        if b == a+2 and d == c+2:
            colors[pos[c]] = 1-colors[pos[a]]
    fixed = {v for i, gap in enumerate(gaps) for v in gap if colors[i]}
    chosen = fixed | {i for i, v in enumerate(order) if v > i}
    bands = chart_depths(order, chosen, 0)
    pairs = [{(b1,b2): j for j, ((_,b1,_),(_,b2,_)) in enumerate(zip(band,band[1:]))}
             for band in bands]
    physical = delayed = 0
    for a, b, c, d in layers:
        use = int(not bool(colors[pos[a]]))
        if b == a+1:
            # Use the color opposite to that of the intervening closing gap.
            use = colors[pos[c]]
            j = pairs[use][b, a]
            assert bands[use][j][2] == bands[use][j+1][2]+1
            physical += 1
        if b == a+2 and d == c+2:
            j = pairs[use][b, a]
            middle = next(i for i, (_, s, _) in enumerate(bands[use]) if s == a+1)
            assert middle < j and bands[use][j][2] == bands[use][j+1][2]+1
            if j-middle >= 8:
                for start in range(max(0,j-7),j+1):
                    deleted = {s for _,s,_ in bands[use][:start]}
                    assert all(v in deleted for v in range(a+1,b))
                delayed += 1
    opens = {v for v in moved if min(order[v], order.index(v)) > v}
    ascent = 0
    for j in range(1, m-2):
        a, b = moved[j:j+2]
        if not (moved[j-1] in opens and a in opens and b in opens):
            continue
        if any(len(gaps[k]) != 1 for k in (j-1,j,j+1)):
            continue
        first, last = gaps[j-1][0], gaps[j+1][0]
        side = int(first not in fixed)
        t = pairs[side][first,last]
        assert (bands[side][t+1][2]-bands[side][t][2]) % 3 == 0
        ascent += 1
    return physical, delayed, ascent


def inflated(mate, gaps):
    pos = []
    n = 0
    for g in gaps:
        pos.append(n)
        n += 1+g
    order = list(range(n))
    for i, j in enumerate(mate):
        order[pos[i]] = pos[j]
    return order


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(469)
    counts = [0,0,0]
    tests = 0
    def check(order):
        global tests
        for j, v in enumerate(inspect(list(order))):
            counts[j] += v
        tests += 1
    for order in permutations(range(7)):
        check(order)
    for mate in noncrossing(7):
        for _ in range(2):
            p = inflated(mate,[rng.randrange(3) for _ in mate])
            check(recut(p,rng.randrange(len(p))))
    for k in range(12,61):
        mate = list(reversed(range(2*k)))
        for gaps in ([1]*(2*k), [rng.randrange(2) for _ in mate]):
            p = inflated(mate,gaps)
            check(p)
            check(recut(p,rng.randrange(len(p))))
    assert min(counts) > 0
    print(f'{tests:,} permutations. Verified {counts[0]:,} physical descending pairs, '
          f'{counts[1]:,} descending pairs after earlier removals and {counts[2]:,} opening comparisons.')
