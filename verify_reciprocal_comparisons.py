"""Check local equal-depth comparisons, both reflections and alternating gap colors."""
from itertools import permutations
from random import Random

from verify_guarded_charts import chart_depths, crossing, defect
from verify_triple_tiles import turn


def features(p):
    n = len(p)
    moved = [i for i,x in enumerate(p) if i != x]
    inv = [0]*n
    for i,x in enumerate(p):
        inv[x] = i
    kind = {i: 'O' if min(p[i],inv[i]) > i else 'C' if max(p[i],inv[i]) < i else 'S'
            for i in moved}
    gaps = [(b-a-1)%n for a,b in zip(moved,moved[1:]+moved[:1])]
    runs = [[(a+j+1)%n for j in range(g)] for a,g in zip(moved,gaps)]
    h = sum(k == 'S' for k in kind.values())
    edges = [(i,p[i]) for i in moved]
    z = sum((a<b) == (c<d) and crossing((a,b),(c,d))
            for j,(a,b) in enumerate(edges) for c,d in edges[j+1:])
    patterns = []
    for j,a in enumerate(moved):
        if kind[a] != 'O' or not gaps[j-1]:
            continue
        k = (j+1)%len(moved)
        b = moved[k]
        if kind[b] == 'C':
            if p[a] == b and p[b] == a:
                patterns.append(('ear',(a-1)%n,a,b,gaps[j]))
            else:
                assert p[a] == b or inv[b] < a < b < p[a]
                assert p[b] == a or p[b] < a < b < inv[a]
        elif kind[b] == 'O' and gaps[j]%3 == 1 and gaps[k]:
            patterns.append(('opens',(a-1)%n,a,b,gaps[j]))
    return moved,runs,patterns,h,z


def assign(runs,quota):
    """Flip a prefix of gaps or use the closer endpoint and repair the quota."""
    first = {x for j,row in enumerate(runs) if j%2 for x in row}
    fixed = set().union(*runs)
    low,high = sorted((len(first),len(fixed)-len(first)))
    if low <= quota <= high:
        current = first.copy()
        for row in runs:
            gap = set(row)
            nxt = current^gap
            a,b = len(current),len(nxt)
            if min(a,b) <= quota <= max(a,b):
                return current^set(row[:abs(a-quota)]),0
            current = nxt
        assert len(current) == quota
        return current,0
    if abs(len(fixed)-len(first)-quota) < abs(len(first)-quota):
        first = fixed-first
    missing = abs(len(first)-quota)
    need = missing
    for row in runs:
        if need and row and ((row[0] in first) == (len(first)>quota)):
            take = min(need,len(row))
            first ^= set(row[:take])
            need -= take
    assert len(first) == quota
    return first,missing


def realized(p,patterns,chosen):
    n = len(p)
    selected = chosen | {i for i,x in enumerate(p) if x > i}
    bands = chart_depths(p,selected,0)
    comparisons = [{(a,b) for (_,a,r),(_,b,s) in zip(band,band[1:])
                    if a<b and (r-s)%3 == 0} for band in bands]
    hits = 0
    for kind,prev,a,b,gap in patterns:
        if not (prev < a < b < n) or (kind == 'opens' and b+1 >= n):
            continue
        color = prev in chosen
        if any((i in chosen) == color for i in range(a+1,b)):
            continue
        if kind == 'opens' and ((b+1 in chosen) != color):
            continue
        endpoint = a if kind == 'ear' else b+1
        assert (prev,endpoint) in comparisons[not color], (p,kind,prev,a,b)
        hits += 1
    return hits


def inspect(p,rng):
    n = len(p)
    moved,runs,patterns,h,z = features(p)
    if not moved:
        return 0,0
    m = len(moved)
    reflected = [n-1-x for x in reversed(p)]
    _,_,reverse,rh,rz = features(reflected)
    assert (h,z) == (rh,rz) and 2*defect(p) == m+h+2*z
    d = sum(max(0,len(g)-1) for g in runs)
    empty = sum(not g for g in runs)
    candidates = len(patterns)+len(reverse)
    assert candidates >= m-3*h-2*z-3*empty-d
    signs = []
    inverse = {v:i for i,v in enumerate(p)}
    for i in moved:
        signs.append('O' if i < min(p[i],inverse[i]) else 'C' if i > max(p[i],inverse[i]) else 'S')
    pairs = [(a,b,len(gap)) for a,b,gap in zip(signs,signs[1:]+signs[:1],runs)]
    j = sum(a == b != 'S' and g > 0 and g%3 != 1 for a,b,g in pairs)
    good = [a if a == b != 'S' and g == 2 else '-' for a,b,g in pairs]
    marked = m-good.count('-')
    starts = sum(b != '-' and a != b for a,b in zip(good[-1:]+good[:-1],good))
    assert candidates >= m-3*h-2*z-3*empty-j
    assert 2*j <= d+marked and j <= d and starts <= m-marked
    quota = rng.randrange(n-m+1)
    chosen,missing = assign(runs,quota)
    other = {n-1-i for i,x in enumerate(p) if x == i and i not in chosen}
    hits = realized(p,patterns,chosen)+realized(reflected,reverse,other)
    assert 2*missing <= abs(2*quota-(n-m))
    # The original cyclic seam and a partially flipped gap disturb only local starts.
    assert hits >= candidates-4*missing-18
    return candidates,hits


def generated(rng):
    n = rng.randrange(18,101)
    k = rng.randrange(2,n//2)
    sites = sorted(rng.sample(range(n),2*k))
    order = list(range(n))
    while sites:
        at = rng.randrange(len(sites)-1)
        a,b = sites[at:at+2]
        del sites[at:at+2]
        order[a],order[b] = b,a
    for _ in range(rng.randrange(6)):
        a,b = rng.sample(range(n),2)
        order[a],order[b] = order[b],order[a]
    return order


def check_twelve_word():
    sites = [i for i in range(17) if i%3 != 2]
    targets = sites+[i for i in range(17) if i not in sites]
    order = [targets.index(i) for i in range(17)]
    assert sum(a>b for i,a in enumerate(order) for b in order[i+1:]) == 30
    for move in (3,5,-8,-8,-10,-11,-13,-14,5,8,-11,-11):
        turn(order,move)
    assert order == list(range(17))


if __name__ == '__main__':
    check_twelve_word()
    rng = Random(14435)
    counts = [0,0]
    for family in (permutations(range(8)),(generated(rng) for _ in range(1800))):
        for p in family:
            a,b = inspect(p,rng)
            counts[0] += a
            counts[1] += b
    print('42120 diagrams, two orientations; candidate comparisons:',counts[0])
    print('Equal-depth comparisons after exact quota assignment:',counts[1])
