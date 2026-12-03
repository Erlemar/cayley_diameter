"""Check the sharp bound for a correcting three-site reversal and full turns.

Each certificate gives n, the width of the protected reversed interval, the
rotation b, the relative permutation in base 36, and a signed sorting word
preceded by its length. All sites and all labels remain distinct.
"""

from collections import Counter
from functools import cache
from gzip import open as gzip_open
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from random import Random

from wrapped4_contract_triples import centered, expand_jumps, jump, sparse_cycle_word, value
from wrapped4_general import outgoing_counts
from wrapped4_growth import all_cut_bounds, envelope


def inversions(p):
    seen = count = 0
    for v in reversed(p):
        count += (seen & ((1 << v) - 1)).bit_count()
        seen |= 1 << v
    return count


def apply(p, letter):
    n = len(p)
    sites = [(abs(letter) - 1 + j) % n for j in range(4)]
    old = [p[j] for j in sites]
    for j, site in enumerate(sites):
        p[site] = old[(j + (1 if letter > 0 else -1)) % 4]


def layers():
    for residue in range(6):
        n = 42 + residue
        top = n * n // 4
        cap = (top + 4) // 3
        for theta in range(6, 13):
            length = top - theta
            if length % 3 or length + 12 <= 3 * cap:
                continue
            for b in range(n):
                q = b * (n-b) - length
                if q > 5:
                    yield residue, n - 2*b, q


def orders(m, h, k, target):
    """Close the ordinary upper and lower arcs from left to right."""
    p = [-1] * m

    def visit(i, upper, lower, cost):
        if cost + len(upper) > target or len(upper) > m-i:
            return
        if i == m:
            if cost == target:
                yield tuple(p)
            return
        forced_end = k <= i < k+h
        if not forced_end:
            yield from visit(i+1, upper + (i,), lower + (i,), cost)
        if i < h:
            return
        for newer, j in enumerate(reversed(upper)):
            next_cost = cost + 1 + newer
            if next_cost > target:
                break
            if (j < h or forced_end) and j != k+h-1-i:
                continue
            rest = tuple(v for v in upper if v != j)
            p[j] = i
            yield from visit(i+1, rest + (i,), lower, next_cost)
            for newer_lower, t in enumerate(reversed(lower)):
                if next_cost + newer_lower > target:
                    break
                p[i] = t
                yield from visit(i+1, rest, tuple(v for v in lower if v != t),
                                 next_cost + newer_lower)
        if not forced_end:
            for newer, j in enumerate(reversed(lower)):
                next_cost = cost + 1 + newer
                if next_cost > target:
                    break
                p[i] = j
                rest = tuple(v for v in lower if v != j)
                yield from visit(i+1, upper, rest + (i,), next_cost)

    for order in visit(0, (), (), 0):
        # In the linear minimum lift movement inside the same half has this sign.
        if all(not (i < t < k or k <= t < i) for i, t in enumerate(order)):
            yield order


@cache
def columns(top, bottom):
    if top == bottom == 0:
        return ((),)
    result = []
    for mask, u, v in ((1,1,0), (2,0,1), (3,1,1)):
        if top >= u and bottom >= v:
            result.extend((mask,) + tail for tail in columns(top-u, bottom-v))
    return tuple(result)


def layouts():
    for residue, difference, q in layers():
        for h in (3, 4):
            for m in range(2*h, 2*q+1):
                for k in range(h, m-h+1):
                    for order in orders(m, h, k, q):
                        assert order[:h] == tuple(reversed(range(k,k+h)))
                        for bits in range(1 << abs(difference)):
                            extra = [i for i in range(abs(difference)) if bits >> i & 1]
                            u = k-h - (len(extra) if difference > 0 else 0)
                            v = m-k-h - (len(extra) if difference < 0 else 0)
                            if min(u,v) < 0:
                                continue
                            for shared in columns(u,v):
                                for gaps in product(range(3), repeat=len(shared)+1):
                                    width = h + len(shared) + sum(gaps)
                                    n = 2*width + abs(difference)
                                    if n % 6 != residue:
                                        continue
                                    retain = max(0, (11-n+5)//6)
                                    for chosen in combinations_with_replacement(range(len(gaps)), retain):
                                        g = [x + 3*chosen.count(i) for i,x in enumerate(gaps)]
                                        top, bottom = list(range(h)), list(range(h))
                                        j = h + g[0]
                                        for i, mask in enumerate(shared):
                                            if mask & 1:
                                                top.append(j)
                                            if mask & 2:
                                                bottom.append(j)
                                            j += 1 + g[i+1]
                                        a, b = j + max(0,difference), j + max(0,-difference)
                                        longer = top if difference > 0 else bottom
                                        longer.extend(j+x for x in extra)
                                        marks = top + [a+t for t in bottom]
                                        z = list(range(a+b))
                                        for i, t in enumerate(order):
                                            z[marks[i]] = marks[t]
                                        yield h, b, tuple(z)


def check_orders():
    """Compare arc enumeration to direct rank permutations on small supports."""
    tests = 0
    for h in (3,4):
        for m in range(2*h,11):
            for k in range(h,m-h+1):
                first = tuple(reversed(range(k,k+h)))
                remaining = [i for i in range(m) if i not in first]
                direct = {6:set(), 7:set()}
                for rest in permutations(remaining):
                    p = first + rest
                    if any(i == t or i < t < k or k <= t < i for i,t in enumerate(p)):
                        continue
                    q = sum(abs(i-t) for i,t in enumerate(p)) - inversions(p)
                    if q in direct:
                        direct[q].add(p)
                for q, expected in direct.items():
                    assert set(orders(m,h,k,q)) == expected
                    tests += 1
    return tests


def check_word(h, b, z, word):
    n, a = len(z), len(z)-b
    assert sorted(z) == list(range(n))
    p = [(t+b) % n for t in z]
    assert p[:h] == list(reversed(range(h)))
    assert all(-a <= t-i <= b for i,t in enumerate(p))
    assert len(word) <= (n*n//4 + 4)//3
    for m in word:
        assert 1 <= abs(m) <= n
        apply(p,m)
    assert p == list(range(n))

    bounds = all_cut_bounds(envelope(n,word))
    def directions(start, end):
        coords = [j % n for j in range(start,end+1)]
        return (any(bounds[j][0] >= j-a for j in coords),
                any(bounds[j][1] <= j+b for j in coords))

    start = h
    for j in range(h,min(a,b)+1):
        if j < min(a,b) and z[j] == j and z[a+j] == a+j:
            continue
        left1, right1 = directions(start,j)
        left2, right2 = directions(a+start,a+j)
        assert (left1 and right2) or (right1 and left2)
        start = j+1


def local_products():
    n = 12
    root = tuple(range(n))
    def ball(start, limit):
        distance = {start: 0}
        frontier = [start]
        for d in range(1,limit+1):
            next_layer = []
            for p in frontier:
                for i in range(n-3):
                    for sign in (1,-1):
                        y = list(p)
                        apply(y,sign*(i+1))
                        key = tuple(y)
                        if key not in distance:
                            distance[key] = d
                            next_layer.append(key)
            frontier = next_layer
        return distance
    prefix = ball(root,3)
    tests = 0
    for h in (3,4):
        for delta in range(-3,h):
            for sign in (1,-1):
                x = list(root)
                x[4:4+h] = reversed(x[4:4+h])
                apply(x,sign*(5+delta))
                correct = False
                if h == 3:
                    for i in (3,4):
                        y = list(root)
                        y[i:i+4] = reversed(y[i:i+4])
                        correct |= x == y
                if not correct:
                    limit = 4 if h == 3 else 5
                    dist = ball(tuple(x),limit-3)
                    assert any(prefix.get(s,99)+d <= limit for s,d in dist.items())
                tests += 1
    return tests


def check_reinsertions():
    rng = Random(203711)
    turns = total = 0
    for _ in range(220):
        m = rng.randrange(3,12)
        width = rng.randrange(3,m+1)
        data = list(range(m))
        data[:width] = reversed(data[:width])
        path = [(0,width-1,0)]
        for _ in range(5):
            m = len(data)
            offset, t = rng.randrange(m), rng.randrange(m)
            data = [value(data,i+offset)-offset for i in range(m)]
            path = [((i-offset)%m,h,s) for i,h,s in path]
            def insert(v):
                lap, rank = divmod(v-t,m)
                return t+3 + lap*(m+3) + rank
            data = list(centered([insert(v) for v in data] + [t,t+1,t+2]))
            trial = list(data)
            path = expand_jumps(trial,path)
            assert trial == list(range(m+3))
            assert sum(outgoing_counts(data)) == sum(h if s else h*(h+1)//2 for _,h,s in path)
            replay = list(data)
            for step in path:
                jump(replay,*step)
            assert replay == trial and sum(s == 0 for _,_,s in path) == 1
            turns += len(path)
            total += 1
    return total, turns


def check_sparse_cycles():
    tests = 0
    for n in range(7,39):
        for d in range(1,n):
            for e in range(n-d):
                start = (3*d-5*e) % n
                sites = [start,start+d] + ([start+d+e] if e else [])
                for reverse in (False,True):
                    p = list(range(n))
                    word = sparse_cycle_word(n, sites, reverse)
                    for letter in word:
                        apply(p,letter)
                    expected = list(range(n))
                    for j,s in enumerate(sites):
                        expected[s % n] = sites[(j+(-1 if reverse else 1)) % len(sites)] % n
                    assert p == expected
                    area = 2*(d+e)-len(sites)+1
                    waste = 3*len(word) - area
                    if not e and d in (1,2):
                        assert waste == (14 if d == 1 else 12)
                    else:
                        assert waste <= 8 or (waste == 10 and area % 3 == 2)
                    tests += 1
    return tests


if __name__ == "__main__":
    rank_tests = check_orders()
    local_tests = local_products()
    contractions, steps = check_reinsertions()
    sparse = check_sparse_cycles()
    required = set(layouts())
    assert len(required) == 13408
    counts = Counter()
    path = Path(__file__).with_name("reversal_island_words.txt.gz")
    with gzip_open(path, "rt") as rows:
        for line in rows:
            n,h,b,order,length,*moves = line.split()
            z = tuple(int(v,36) for v in order)
            h,b = int(h),int(b)
            word = tuple(map(int,moves))
            assert len(z) == int(n) and len(word) == int(length)
            required.remove((h,b,z))
            check_word(h,b,z,word)
            counts[len(z)] += 1
    assert not required
    print(f"{sum(counts.values()):,} growing words at sizes {min(counts)} through {max(counts)}")
    print(f"{rank_tests} direct rank comparisons, {local_tests} signed local products")
    print(f"{contractions:,} nested insertions replayed with {steps:,} logical operations")
    print(f"{sparse:,} sparse cycle words replayed on their physical circles")
