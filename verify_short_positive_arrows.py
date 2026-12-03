"""Check the counting lemma for short positive arrows in a linear chart."""

from itertools import combinations, permutations
from math import isqrt
from random import Random


def crossing_count(arrows):
    return sum(a < c < b < d or c < a < d < b
               for (a, b), (c, d) in combinations(arrows, 2))


def check_bins(n, arrows, t):
    """Check the integer charges even when the final square-root estimate is loose."""
    if n < t:
        return 0
    arcs = [(a, b) for a, b in arrows if b - a > 4*t]
    p = len(arcs)
    z = crossing_count(arcs)
    count = n//t
    widths = [t]*(count-1) + [n-(count-1)*t]
    source = [0]*count
    target = [0]*count
    for a, b in arcs:
        source[min(a//t, count-1)] += 1
        target[min(b//t, count-1)] += 1
    adjacent = sum(source[i]*target[i+1] for i in range(count-1))
    surplus = [max(0, a+b-w) for a, b, w in zip(source, target, widths)]
    assert adjacent + sum(v*(v-1)//2 for v in surplus) <= z

    starts = [4*a >= t for a in source]
    ends = [4*b >= t for b in target]
    if any(a and b for a, b in zip(starts, ends[1:])):
        assert 16*z >= t*t
        return 0

    light = sum(not (a or b) for a, b in zip(starts, ends))
    protected = [bool(i and starts[i-1]) or bool(i+1 < count and ends[i+1])
                 for i in range(count)]
    paid = sum(v for v, ok in zip(surplus, protected) if ok)
    exceptional = [v for v, ok in zip(surplus, protected) if v and not ok]
    assert light >= 1 and len(exceptional) <= 2*(light-1)
    assert t*paid <= 8*adjacent
    assert 2*(2*p-n) <= 2*(paid+sum(exceptional))-t*light
    if t >= 4 and (t-4)**2 >= 32*z:
        assert 4*(n-2*p) >= t
    return int(bool(exceptional))


def rook_placements(n):
    """Every increasing partial map with distinct starts and distinct targets."""
    def visit(i, used, arcs):
        if i == n:
            yield tuple(arcs)
            return
        yield from visit(i+1, used, arcs)
        for j in range(i+1, n):
            if j not in used:
                yield from visit(i+1, used | {j}, arcs+[(i, j)])
    yield from visit(0, set(), [])


def check_quantiles(n, arcs):
    p, z = len(arcs), crossing_count(arcs)
    lengths = sorted(b-a for a, b in arcs)
    accounted = 0
    for lag in range(1, n):
        long = [(i, v) for i, v in arcs if v-i > lag]
        witnesses = {i+lag for i, _ in long} & {v for _, v in long}
        assert len(witnesses) >= max(0, 2*len(long)-n+lag)
        accounted += len(witnesses)
    assert accounted <= z
    # Ceil of 4(1+sqrt(2z)), using only integer arithmetic.
    root = isqrt(32*z)
    first = 4 + root + (root*root != 32*z)
    for k, length in enumerate(lengths, 1):
        t = max(first, 4*max(0, n-2*p+2*k-2)+1)
        assert length <= 4*t
        assert length <= max(1, n-2*p+2*z+2*k-1)
        assert length <= max(0,n-2*(p-k+1)) + (1+isqrt(1+8*z))//2


def check_local_guards(order, rng):
    from verify_guarded_charts import chart_depths, defect, recut

    n = len(order)
    m = sum(i != v for i,v in enumerate(order))
    q = defect(order)
    z = q-(m+1)//2
    bin_size = 6+isqrt(6*z)
    k = max(1,n//bin_size)
    span = min(n,2*((n+k-1)//k))
    cuts = [j*n//k for j in range(k+1)]
    choices = [(0,n)] if k==1 else list(zip(cuts,cuts[2:]))
    for start,end in choices:
        local = [i-start for i in range(start,end) if start <= order[i] < end]
        if len(local)>=2:
            break
    else:
        raise AssertionError("No two local arrows")
    p = recut(order,start)
    plus = {i for i,v in enumerate(p) if v>i}
    ties = {i for i,v in enumerate(p) if v==i}
    low,high = max(1,len(plus)),min(n-1,len(plus)+len(ties))
    if low>high:
        return 0
    b = rng.choice((low,high,rng.randint(low,high)))
    selected = plus | set(sorted(ties)[:b-len(plus)])
    before = selected.copy()
    first,second = local[:2]
    if (first in selected)!=(second in selected):
        if first not in selected:
            first,second = second,first
    else:
        candidate = [i for i in range(n) if (i in selected)!=(first in selected)]
        other = min(candidate,key=lambda i:abs(p[i]-i))
        if first in selected:
            selected.remove(second)
            selected.add(other)
        else:
            selected.remove(other)
            selected.add(first)
        assert abs(p[other]-other) <= abs(n-2*b)+(1+isqrt(1+8*z))//2
    assert first in selected and second not in selected and len(selected)==b
    u = sum(abs(p[i]-i) for i in before^selected)
    blanks = [min(i for i in range(n) if i not in selected),min(p[i] for i in selected)]
    assert sum(blanks)+u <= 2*(span-1)+abs(n-2*b)+(1+isqrt(1+8*z))//2
    area = sum(r for band in chart_depths(p,selected,0) for _,_,r in band)
    assert area <= b*(n-b)-q+2*u
    return 1


def check_chord_guards(order):
    """Follow the first permanent blank in both lists around two empty chord arcs."""
    n = len(order)
    moving = sum(i != v for i, v in enumerate(order))
    inversions = sum(a > b for a, b in combinations(order, 2))
    defect = sum(abs(i-v) for i, v in enumerate(order))-inversions
    retained = []
    for i, j in enumerate(order):
        if i < j and order[j] == i:
            if all(not (a < i < b < j or i < a < j < b) for a, b in retained):
                retained.append((i, j))
    if not retained:
        return False
    endpoints = {v for edge in retained for v in edge}
    empty = []
    for a, b in retained:
        for start, end in ((a, b), (b, a)):
            width = (end-start) % n
            inner = {(start+i) % n for i in range(1, width)}
            if inner & endpoints:
                continue
            crossing = sum(order[i] not in inner for i in inner)
            chart = [(order[(start+i) % n]-start) % n for i in range(n)]
            front = {i for i, v in enumerate(chart) if i < v}
            rear = {v for i, v in enumerate(chart) if i >= v}
            assert width not in front | rear
            before = sum(i < width for i in front)+sum(i < width for i in rear)
            assert before == 2+len(inner)+crossing
            empty.append((inner, len(inner)+crossing))
    assert len(empty) >= 2
    assert not empty[0][0] & empty[1][0]
    assert empty[0][1]+empty[1][1] <= n-4*moving+6*defect
    return True


def main():
    tested = 0
    for n in range(1, 10):
        for arcs in rook_placements(n):
            check_quantiles(n, arcs)
            for t in (1, 2):
                check_bins(n, arcs, t)
            tested += 1
    assert tested == 26442
    rng = Random(418045)
    local_guards = 0
    charts = bins = exceptional = 0
    for _ in range(350):
        n = rng.randrange(24, 180)
        order = list(range(n))
        rng.shuffle(order)
        local_guards += check_local_guards(order,rng)
        for permutation in (order, [n-1-i for i in range(n)]):
            arcs = [(a, b) for a, b in enumerate(permutation) if a < b]
            check_quantiles(n, arcs)
            charts += 1
            for t in range(1, min(17, n//4)+1):
                exceptional += check_bins(n, arcs, t)
                bins += 1

    # Two nested families abutting at a shared endpoint give a positive
    # bin surplus between a run of targets and a run of sources.
    for t in range(4, 16):
        arms = 8*t
        gap = 5*t
        # Place the shared site at the start of a bin.
        shared = 2*arms + gap
        n = 2*shared + 1
        arcs = [(i, shared-i) for i in range(arms)]
        arcs += [(shared+i, n-1-i) for i in range(arms)]
        exceptional += check_bins(n, arcs, t)
        bins += 1
    assert exceptional > 0

    for r in range(2, 19):
        outer = r*r
        n = 2*(outer+r)
        arcs = [(i, n-i-1) for i in range(outer)]
        arcs += [(outer+i, outer+i+r) for i in range(r)]
        assert len(arcs) == n//2 and min(b-a for a, b in arcs) == r
        assert crossing_count(arcs) == r*(r-1)//2
        permutation = list(range(n))
        for i,j in arcs:
            permutation[i],permutation[j] = j,i
        local_guards += check_local_guards(permutation,rng)
    guard_count = sum(check_chord_guards(p) for p in permutations(range(8)))
    for _ in range(600):
        n = rng.randrange(12, 80)
        order = list(range(n))
        ranks = order.copy()
        rng.shuffle(ranks)
        marker = rng.randrange(n//2)
        active = ranks[:marker]
        if active:
            for i, j in zip(active, active[1:]+active[:1]):
                order[i] = j
        for a, b in zip(ranks[marker::2], ranks[marker+1::2]):
            order[a], order[b] = b, a
        guard_count += check_chord_guards(order)
    print(f"{tested:,} exhaustive partial maps, {charts} larger charts, {bins:,} bin checks.")
    print(f"{exceptional} checks with exceptional surplus and 17 nested examples.")
    print(f"{guard_count:,} reciprocal-chord checks on both request lists.")
    print(f"{local_guards} two-arrow assignments, with exact quotas and both blank positions.")


if __name__ == "__main__":
    main()
