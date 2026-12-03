"""Verify the closed-interval reduction for compatible minimum lifts at defects 21 and 27."""

from collections import Counter
from functools import cache
from itertools import permutations, product

from verify_compatible_stages import verify as stage_parameters


@cache
def fewest_low(levels, middle, area, clips):
    """Minimum number of middle rows removed by the first paid clips."""
    states = {(0, 0, 0): 0}
    for height in range(1, levels):
        updated = states.copy()
        for (distinct, count, total), low in states.items():
            for copies in range(1, min(middle-count, (area-total)//height)+1):
                key = distinct+1, count+copies, total+height*copies
                candidate = low + copies*(distinct < clips)
                updated[key] = min(updated.get(key, 1000), candidate)
        states = updated
    return min((low for (k, count, total), low in states.items()
                if count == middle and total == area and k >= clips), default=1000)


def upper_requirements(limit):
    """Fewest occupied upper gaps capable of preventing three consecutive eligible rows."""
    answer = {}
    for first in range(3):
        states = {(first, 0, 0): 0}
        for size in range(1, limit+1):
            updated = {}
            for (suffix, eligible, lower), upper in states.items():
                for low in (0, 1):
                    run = (1+suffix)*low
                    for gap in range(3-run):
                        for occupied in (0, 1):
                            key = gap if occupied else run+gap, eligible+low, lower+gap
                            updated[key] = min(updated.get(key, 1000), upper+occupied)
            states = updated
            for (suffix, eligible, lower), upper in states.items():
                if suffix == first:
                    key = size, eligible, lower
                    answer[key] = min(answer.get(key, 1000), upper)
    return answer


def possible_sizes(cases, defects):
    limit = max(4*q//3 for q in defects)
    upper = upper_requirements(limit)
    rows = []
    for n, z, maximum, middle, q, _ in cases:
        if q not in defects:
            continue
        t = middle+z-maximum
        clips = (3*((n*n//4+4)//3)-maximum*(n-maximum)+q)//6
        eligible = fewest_low(maximum//3, middle, (maximum*t-q)//3, clips)
        for size in range(max(7, middle), 4*q//3+1):
            lower = maximum+t-size
            tops = n-size-lower
            if 0 < t < size and tops > 0 and upper.get((size, size-middle+eligible, lower), 1000) <= tops:
                rows.append((q, n, z, maximum, middle, size, clips))
    return rows


def cycles(p):
    seen = set()
    result = []
    for i in range(len(p)):
        if i in seen:
            continue
        orbit = []
        while i not in seen:
            seen.add(i)
            orbit.append(i)
            i = p[i]
        result.append(orbit)
    return result


def insertion_cycles(p, goal):
    """Insert each next maximum on one arrow with zero extra ordinary defect."""
    if len(p) == goal:
        yield p
        return
    new = len(p)
    for i, j in enumerate(p):
        if any(v>j for v in p[:i]) and any(v<j for v in p[i+1:]):
            continue
        yield from insertion_cycles(p[:i]+(new,)+p[i+1:]+(j,), goal)


def local_orders():
    for size in (4, 7, 10):
        count = 0
        for p in insertion_cycles((0,), size):
            count += 1
            yield p, [list(range(size))]
        assert count == {4: 6, 7: 394, 10: 41586}[size]
    for p in permutations(range(6)):
        pieces = cycles(p)
        if sorted(map(len, pieces)) != [3, 3]:
            continue
        q = sum(abs(i-j) for i,j in enumerate(p)) - sum(
            v>w for i,v in enumerate(p) for w in p[i+1:])
        if q == 6:
            yield p, pieces


def local_ranks(p, pieces):
    """Solve the internal prefix-potential congruences; their differences are lower counts."""
    h = len(p)
    # Forward values are absolute outgoing counts. Backward values lack the common maximum.
    base = [sum(i<k<p[k]<j for k in range(i+1,j)) if i<j else
            j-i+sum(j<p[k]<k for k in range(j+1,i)) for i,j in enumerate(p)]
    phase = [None]*h
    for orbit in pieces:
        i = orbit[0]
        phase[i] = 0
        while True:
            j = p[i]
            required = (phase[i]-base[i])%3
            if phase[j] is not None:
                if phase[j] != required:
                    return
                break
            phase[j] = required
            i = j
    for extra in product(range(3), repeat=len(pieces)-1):
        potential = phase.copy()
        for orbit, shift in zip(pieces[1:], extra):
            for i in orbit:
                potential[i] += shift
        gaps = tuple((v-u)%3 for u,v in zip(potential, potential[1:]))
        prefix = [0]
        for gap in gaps:
            prefix.append(prefix[-1]+gap)
        yield gaps, tuple(base[i]+prefix[j]-prefix[i] for i,j in enumerate(p))


def leaf_price(p, gap, height, maximum, free_top):
    """A unit pays two extra turns. Four units buy a stable bridge with arbitrary upper padding."""
    target = [0]*len(p)
    for i,j in enumerate(p):
        target[j] = height[i]
    price = 1000
    for values in (height, target):
        for i,v in enumerate(values):
            if (0 if i==0 else gap[i-1])+(0 if i==len(gap) else gap[i]) >= 2:
                price = min(price, v//3)
        rows = [v for i,c in enumerate(values) for v in (c, *([0]*gap[i] if i<len(gap) else []))]
        for first in sorted(set(rows)):
            zeros = [i for i,v in enumerate(rows) if v<=first]
            for i,k in zip(zeros, zeros[2:]):
                stop = min((v for v in rows[i:k+1] if v>first), default=maximum)
                final = 0 if free_top and stop>=maximum-3 else (maximum-stop)//3
                price = min(price, first//3+4+final)
    return price


def verify():
    rows = possible_sizes(stage_parameters(), {21, 27})
    counts = Counter()
    data = {(M, budget, z, 3*(z+m)>2*n) for _,n,z,M,m,_,budget in rows}
    exceptional = {key:set() for key in data}
    for q,n,z,M,m,s,budget in rows:
        assert 4*q//3-s<=4 and s>q+1 and 3*(z+m)>2*n
        assert (q==21 and z<=8 and budget>=4) or (q==27 and z==6 and budget>=5)
        counts[q] += 1
    assert counts == {21:74, 27:15}
    for p, pieces in local_orders():
        kind = len(p),len(pieces)
        for gaps, base in local_ranks(p, pieces):
            for key in data:
                M,budget,z,free_top = key
                height = tuple(v+(M if j<i else 0) for i,(j,v) in enumerate(zip(p,base)))
                if min(height)<0 or max(height)>=M:
                    continue
                marked_zeros = height.count(0)
                local_zeros = sum(gaps)+marked_zeros
                assert local_zeros>=3
                if local_zeros+3>z:
                    continue
                if leaf_price(p,gaps,height,M,free_top)>budget:
                    exceptional[key].add((kind,local_zeros,p,gaps))
    single = ((6,2),5,(3,2,5,4,0,1),(1,0,1,0,1))
    for (M,budget,z,free), outcomes in exceptional.items():
        assert outcomes == ({single} if z==8 and budget==4 else set())
    print('Feasible rank sizes at defects 21 and 27:',dict(counts))
    print('Four connected block types checked. Only the six-rank, five-zero block can exceed four units.')


if __name__ == '__main__':
    verify()
