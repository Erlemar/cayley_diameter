"""Compose local sorting certificates with one change of the allowed linear cut.

A certificate on a linear interval is (sigma,b,front,back). On that
interval sigma * front * rho_b * back is identity. The physical sorting
word on the circle is front followed by back translated by b.
"""

from wrapped4_blocks import exchange
from wrapped4_bridge import apply_affine
from wrapped4_general import shifted, undo
from wrapped4_growth import stage, step


def physical_word(tile):
    sigma,b,front,back = tile
    n = len(sigma)
    assert all(1 <= abs(m) <= n-3 for m in (*front,*back))
    return list(front)+list(shifted(back,b,n))


def check(tile):
    sigma,b,_,_ = tile
    n = len(sigma)
    assert sorted(sigma) == list(range(n)) and 0 <= b <= n
    end = apply_affine([(v+b) % n for v in sigma],physical_word(tile))
    assert [v%n for v in end] == list(range(n))


def join_two(left, right):
    """Exchange the two inner bands before the global rotation and the other two after."""
    s, b, a_front, a_back = left
    t, d, b_front, b_back = right
    n, h = len(s), len(t)
    size = n+h
    first = list(a_front)
    first.extend(shifted(b_front, n, size))
    first.extend(exchange(b, n-b, d, size))
    second = list(exchange(n-b, h-d, b, size))
    second.extend(a_back)
    second.extend(shifted(b_back, n, size))
    return tuple(s)+tuple(n+i for i in t), b+d, first, second


def concatenate(tiles):
    """Join centered or uncentered certificates whose cross-band exchanges are divisible."""
    layer = list(tiles)
    if not layer:
        raise ValueError("At least one interval is required.")
    while len(layer) > 1:
        pairs = [join_two(layer[i], layer[i+1]) for i in range(0, len(layer)-1, 2)]
        if len(layer)%2:
            pairs.append(layer[-1])
        layer = pairs
    return layer[0]


def common_cut(tile, d):
    """Test both monotone cut paths using the two ends of the word separately."""
    sigma,b,front,back = tile
    n = len(sigma)
    def bounds(word):
        left = right = d
        for m in word:
            left = step(n,left,-1,m)
            right = step(n,right,1,m)
        return left,right
    la,ra = bounds(front)
    lc,rc = bounds(undo(back))
    return ra <= b+lc and la >= b-n+rc


def insert(tile, d, inner):
    """Insert a whole decorated interval at a common cut of a linear certificate."""
    return insert_many(tile, [(d, inner)])


def insert_many(tile, intervals):
    """Insert two-part certificates simultaneously at distinct protected cuts."""
    sigma,b,front,back = tile
    n = len(sigma)
    intervals = sorted(intervals, key=lambda x: x[0])
    if not intervals:
        return tile
    packets, pieces = [], []
    extra = added_left = inside_area = inside_length = 0
    for d,(delta,e,inner_front,inner_back) in intervals:
        h = len(delta)
        if not 0 <= d < n or (pieces and pieces[-1][0] == d):
            raise ValueError("Use distinct cuts on the host interval.")
        if not 0 <= e <= h or h%3 or e%3 or not common_cut(tile,d):
            raise ValueError("Each interval needs a common cut and triple-sized parts.")
        pieces.append((d,d+extra,delta,inner_front,inner_back))
        packets.extend([(d,-1)]*(e//3)+[(d,1)]*((h-e)//3))
        extra += h
        added_left += e
        inside_area += e*(h-e)
        inside_length += len(inner_front)+len(inner_back)
    size, offset = n+extra,b+added_left
    signs = [sign for _,sign in packets]
    cuts = [d for d,_ in packets]
    goals = [d+(b if sign>0 else b-n) for d,sign in packets]
    def advance(word):
        nonlocal cuts
        result = []
        for m in word:
            ends = [step(n,x,sign,m) for x,sign in zip(cuts,signs)]
            assert all(sign*(g-x)>=0 for sign,g,x in zip(signs,goals,ends))
            outside = [y if sign*m>0 else x for x,y,sign in zip(cuts,ends,signs)]
            if cuts != outside:
                result.extend(stage(n,packets,cuts,outside,one_interval=True))
            result.extend(stage(n,packets,outside,ends,m,one_interval=True))
            cuts = ends
        return result
    first = [move for _,at,_,inner_front,_ in pieces for move in shifted(inner_front,at,size)]
    first.extend(advance(front))
    mid = [max(x,b) if sign>0 else min(x,b) for x,sign in zip(cuts,signs)]
    if mid != cuts:
        first.extend(stage(n,packets,cuts,mid,one_interval=True))
        cuts = mid
    second = advance(shifted(back,b,n))
    if cuts != goals:
        second.extend(stage(n,packets,cuts,goals,one_interval=True))
    second = list(shifted(second,-offset,size))
    for _,at,_,_,inner_back in pieces:
        second.extend(shifted(inner_back,at,size))
    old = [i+sum(len(delta) for d,_,delta,_,_ in pieces if d<=i) for i in range(n)]
    embedded = list(range(size))
    for i,v in enumerate(sigma):
        embedded[old[i]] = old[v]
    for _,at,delta,_,_ in pieces:
        embedded[at:at+len(delta)] = [at+v for v in delta]
    cross_area = offset*(size-offset)-b*(n-b)-inside_area
    assert len(first)+len(second) == len(front)+len(back)+inside_length+cross_area//3
    assert all(1 <= abs(m) <= size-3 for m in (*first,*second))
    return tuple(embedded),offset,first,second


def insert_physical_many(relative, b, word, intervals):
    """Carry two-part intervals through a physical word at distinct doubly protected cuts."""
    n = len(relative)
    pieces = []
    extra = added_left = local_length = local_area = 0
    packets = []
    for d, (sigma, e, front, back) in sorted(intervals, key=lambda item: item[0]):
        h = len(sigma)
        if not 0 <= d < n or (pieces and d == pieces[-1][0]):
            raise ValueError("Use distinct cuts on the host circle.")
        if h % 3 or e % 3 or not 0 <= e <= h:
            raise ValueError("The inserted interval must have two triple-divisible bands.")
        pieces.append((d, d+extra, sigma, front, back))
        packets.extend([(d, -1)]*(e//3) + [(d, 1)]*((h-e)//3))
        extra += h
        added_left += e
        local_length += len(front)+len(back)
        local_area += e*(h-e)
    size, offset = n+extra, b+added_left
    cuts = [d for d, _ in packets]
    goals = [d+(b if sign > 0 else b-n) for d, sign in packets]
    result = [m for _, at, _, front, _ in pieces for m in shifted(front, at, size)]
    for m in word:
        ends = [step(n, x, sign, m) for x, (_, sign) in zip(cuts, packets)]
        if any(sign*(goal-x) < 0 for goal, x, (_, sign) in zip(goals, ends, packets)):
            raise ValueError("The physical word exceeds a prescribed cut displacement.")
        outside = [y if sign*m > 0 else x for x, y, (_, sign) in zip(cuts, ends, packets)]
        if cuts != outside:
            result.extend(stage(n, packets, cuts, outside, one_interval=True))
        result.extend(stage(n, packets, outside, ends, m, one_interval=True))
        cuts = ends
    if cuts != goals:
        result.extend(stage(n, packets, cuts, goals, one_interval=True))
    for _, at, _, _, back in pieces:
        result.extend(shifted(back, at+offset, size))
    sites = [i+sum(len(p[2]) for p in pieces if p[0] <= i) for i in range(n)]
    embedded = list(range(size))
    for i, target in enumerate(relative):
        embedded[sites[i]] = sites[target]
    for _, at, sigma, _, _ in pieces:
        embedded[at:at+len(sigma)] = [at+v for v in sigma]
    cross_area = offset*(size-offset)-b*(n-b)-local_area
    assert len(result) == len(word)+local_length+cross_area//3
    return [(v+offset) % size for v in embedded], result


def insert_physical(relative, b, word, d, inner):
    """Insert a two-part interval at a protected seam of any physical word."""
    return insert_physical_many(relative, b, word, [(d, inner)])
