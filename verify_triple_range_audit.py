"""Independent signed-order, graph, and finite arithmetic checks for the triple-bin theorem."""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt


def maximum_matching(edges, n):
    neighbors = [0]*n
    for i,j in edges:
        neighbors[i] |= 1 << j
        neighbors[j] |= 1 << i
    @lru_cache(maxsize=None)
    def recurse(mask):
        if not mask:
            return 0
        first = mask & -mask
        rest = mask ^ first
        best = recurse(rest)
        options = neighbors[first.bit_length()-1] & rest
        while options:
            v = options & -options
            options ^= v
            best = max(best, 1+recurse(rest^v))
        return best
    return recurse((1 << n)-1)


def reduced_route(w):
    """Bubble-sort an affine window from a changing scan origin."""
    n = len(w)
    values, labels = list(w), list(range(n))
    crossings = []
    while values != list(range(n)):
        for s in range(n):
            i = (3*len(crossings)-s) % n
            j = (i+1) % n
            wrap = n if j == 0 else 0
            if values[i] > values[j]+wrap:
                crossings.append((labels[i],labels[j]))
                values[i],values[j] = values[j]+wrap,values[i]-wrap
                labels[i],labels[j] = labels[j],labels[i]
                break
        else:
            raise AssertionError(w)
    return crossings


def restriction(w, keep, route):
    n, k = len(w), len(keep)
    images = sorted(w[i] % n for i in keep)
    values = [k*(w[i]//n)+images.index(w[i]%n) for i in keep]
    shift, remainder = divmod(sum(values)-k*(k-1)//2, k)
    assert not remainder
    values = [a-shift for a in values]
    displacements = [a-i for i,a in enumerate(values)]
    labels = list(keep)
    count = 0
    for a,b in route:
        if a in keep and b in keep:
            i = labels.index(a)
            j = (i+1) % k
            wrap = k if not j else 0
            assert labels[j] == b and values[i] > values[j]+wrap
            values[i],values[j] = values[j]+wrap,values[i]-wrap
            labels[i],labels[j] = labels[j],labels[i]
            count += 1
    assert values == list(range(k))
    return max(displacements)-min(displacements), count


def check_routes():
    boards = projections = peels = 0
    for n in range(3, 9):
        for y in permutations(range(n)):
            residues = [(v-i) % n for i,v in enumerate(y)]
            ordered = sorted(range(n), key=lambda i: -residues[i])
            for i in ordered[:sum(residues)//n]:
                residues[i] -= n
            if max(residues)-min(residues) != n-1:
                continue
            w = [i+r for i,r in enumerate(residues)]
            steps = reduced_route(w)
            edges = {(i,j) for i in range(n) for j in range(i+1,n)
                     if w[i] > w[j] or w[j] > w[i]+n}
            assert set(tuple(sorted(e)) for e in steps) == edges and len(steps) == len(edges)
            theta = n*n//4-len(steps)
            assert theta > n-2 or maximum_matching(edges, n) >= n-theta-1
            boards += 1
            if n <= 6:
                for k in range(1,n):
                    for keep in combinations(range(n),k):
                        restriction(w, keep, steps)
                        projections += 1
            hi = [i for i in range(n) if residues[i] == max(residues)]
            lo = [i for i in range(n) if residues[i] == min(residues)]
            f = min(len(hi),len(lo))
            if f >= 2:
                for left in combinations(hi, f):
                    for right in combinations(lo, f):
                        assert all(tuple(sorted((i,j))) in edges for i in left for j in right)
                        keep = [i for i in range(n) if i not in left and i not in right]
                        spread, count = restriction(w, keep, steps)
                        assert spread < len(keep) and len(keep)**2//4-count == theta-f
                        peels += 1
    print('Full range-(m-1) labeled boards', boards, 'arbitrary projections', projections,
          'balanced extreme deletions', peels, flush=True)


def terminal_arithmetic():
    """All compressed sizes, singleton counts and matching ranks below the analytic cutoff."""
    tested = 0
    for m in range(15,324):
        for s in range(m//2+1):
            offset = 1 if not s else 5*s*(s-1)//2
            min_theta = m//2+offset
            if min_theta > m-3:
                continue
            isolated = 2 if not s else s
            for removed in range(2,(m-isolated)//2+1):
                k = m-2*removed
                saved = (removed+1)//2
                lo = min_theta-removed
                hi = m-3-removed
                T = k*k//4
                for rank in range((k-isolated)//2+1):
                    active = k-isolated
                    edges = min(active*(active-1)//2,
                                rank*(2*rank-1) + rank*max(2,active-2*rank))
                    if not rank:
                        if lo <= T <= hi:
                            assert 3*k+2*s-saved <= 3*T+1+(m%2)
                            tested += 1
                        continue
                    for same_range in (False,True):
                        floor = k-2 if same_range else k-1
                        if same_range:
                            floor = max(floor, k-rank-1)
                        limit = min(edges,2) if same_range and k==4 and rank==1 else edges
                        deficit = max(lo, floor, T-limit)
                        if deficit > min(hi,T-1):
                            continue
                        path = int(same_range and k==4 and rank==1 and T-deficit==2)
                        assert 3*(k-deficit-rank)+2*s-saved-path <= 1+(m%2), (m,s,k,rank)
                        tested += 1
    assert 5+4*isqrt(324) < 324/4-1.5
    print('Terminal finite parameter cases', tested, 'large-size cutoff', 324, flush=True)


def check_adjacent():
    from verify_fixed_label_bound import q_value
    def adjacent(p):
        n = len(p)
        return max(s*(n-s)-q_value([(v-s) % n for v in p]) for s in range(n))
    for k,m in ((2,3),(2,4),(3,3)):
        orders = list(permutations(range(k)))
        maxima = [-1,-1]
        for y in permutations(range(m)):
            for u in product(orders, repeat=m):
                p = [k*y[i]+j for i,order in enumerate(u) for j in order]
                d = adjacent(p)
                maxima[d%2] = max(maxima[d%2], d)
        hi = k*k*(m*m//4)
        assert sorted(maxima) == [hi-1,hi]
    p = [(i+15)%33 for i in range(33)]
    p[0],p[1] = p[1],p[0]
    assert adjacent(p) == 269
    print('Exact adjacent bin maxima checked; 33-site odd witness has adjacent distance 269.')


def isolated_census():
    """Count rooted isolated cases by the inversion polynomials of band-limited permutations."""
    totals = []
    for m in range(9,15):
        k = m-1
        shift = factorial(k).bit_length()
        digit = (1 << shift)-1
        full = (1 << k)-1
        threshold = m*m//4-m+3
        @lru_cache(maxsize=None)
        def bounded(above, below):
            if min(above, below) < 0:
                return 0
            allowed = [sum(1 << v for v in range(max(0,i-below),min(k,i+above+1)))
                       for i in range(k)]
            polynomials = [0]*(full+1)
            polynomials[0] = 1
            for seen, poly in enumerate(polynomials):
                if not poly or seen == full:
                    continue
                available = allowed[seen.bit_count()] & ~seen
                while available:
                    v = available & -available
                    available ^= v
                    inversions = (seen >> v.bit_length()).bit_count()
                    polynomials[seen|v] += poly << (shift*inversions)
            poly = polynomials[full] >> (threshold*shift)
            total = 0
            while poly:
                total += poly & digit
                poly >>= shift
            return total
        total = 0
        for a in range(m):
            b = m-1-a
            total += bounded(a,b)-bounded(a-1,b)-bounded(a,b-1)+bounded(a-1,b-1)
        totals.append(total)
    assert totals == [133,304,1548,3710,19071,47270]
    print('Isolated boards at the specified root', totals, 'total', sum(totals), flush=True)


def full_range_census():
    """Count the full-range eleven-bin frontier from arc diagrams and Burnside's lemma."""
    from wrapped4_layers import arc_steps
    n, depth = 11, 8
    top = n*n//4
    labeled = [0]*(depth+1)
    rotations = [0]*(depth+1)
    states = {(0,0,0): 1}
    for movers in range(n-1):
        for (height,lower,q),count in states.items():
            if height:
                continue
            # Full range requires both winding choices at the fixed sites.
            for width in range(movers-lower+1, n-lower):
                deficit = top-width*(n-width)+q
                if deficit <= depth:
                    labeled[deficit] += comb(n,movers)*count
                    if not movers:
                        rotations[deficit] += count
        states = arc_steps(states, depth)
    orbits = []
    for count, fixed in zip(labeled, rotations):
        quotient, remainder = divmod(count+(n-1)*fixed,n)
        assert not remainder
        orbits.append(quotient)
    assert orbits[::-1] == [183336,131302,74486,31440,9060,1630,182,10,2]
    print('Full-range frontier by distance 22 through 30', orbits[::-1],
          'labeled orders', sum(labeled), 'cyclic orbits', sum(orbits), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check_routes()
    isolated_census()
    full_range_census()
    terminal_arithmetic()
    check_adjacent()
