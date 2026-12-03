"""Check nearest complete-sum permutations and the half-interval bound from doubled edges."""
from fractions import Fraction
from math import isqrt

from verify_reflection_triple_bound import inversions, maximum_half_costs
from wrapped4_general import minimum_lift, outgoing_counts


def cone_excess(r):
    return max(0, r - 1)**2 // 2


def edge_cover(n, forced):
    """Minimum cyclic vertex cover when an occupied vertex carries its swap multiplicity."""
    cost = [1] * n
    required = [False] * n
    for i, m in enumerate(forced):
        vertex = 2*i % n
        cost[vertex] = max(1, m)
        required[vertex] = m > 0
    infinity = n*n + 1
    best = infinity
    for first in (0, 1):
        if required[0] and not first:
            continue
        active = [infinity, infinity]
        active[first] = first*cost[0]
        for j in range(1, n):
            active = [infinity if required[j] else active[1], min(active) + cost[j]]
        best = min(best, active[1], active[0] if first else infinity)
    return best


def cone_controls():
    checked = 0
    for n in range(5, 76, 2):
        h = n//2
        def distance(i, j):
            return min((i-j) % n, (j-i) % n)
        for r in range(h+1):
            values = []
            for k in range(r+1):
                forced = [max(0, k-distance(i, 0), r-k-distance(i, h)) for i in range(n)]
                values.append(edge_cover(n, forced))
                checked += 1
            assert min(values) == h+1+cone_excess(r)
    print("Exact edge-cover relaxations", checked, flush=True)


def nearest_orders(n):
    h = n//2
    result = set()
    for start in range(n):
        for first in (0, 1):
            p = list(range(n))
            for parity in (first, 1-first):
                for j in range(parity, h+1, 2):
                    a, b = (start+j) % n, (start+j+1) % n
                    p[a], p[b] = p[b], p[a]
            result.add(tuple(p))
    assert len(result) == 2*n
    return result


def complete_controls():
    for n in (5, 7, 9, 11, 13):
        h = n//2
        full = (1 << n)-1
        p = [0]*n
        nearest = nearest_orders(n)
        observed = set()
        count = 0
        halves = [sum(1 << ((i+j) % n) for j in range(h)) for i in range(n)]
        def visit(i, unused, available):
            nonlocal count
            if i == n:
                count += 1
                if n == 13:
                    # Equality is independently checked by radius below, avoiding
                    # the 13 rotated minimum lifts of every normalized permutation.
                    return
                for shift in range(n):
                    w = tuple((x+shift) % n for x in p)
                    length = sum(outgoing_counts(minimum_lift(w)))
                    if not length:
                        continue
                    if length == h+1:
                        observed.add(w)
                    for start, half in enumerate(halves):
                        r = sum(not (half & (1 << w[(start+j) % n])) for j in range(h))
                        assert length >= h+1+cone_excess(r)
                return
            bits = unused
            while bits:
                bit = bits & -bits
                bits ^= bit
                x = bit.bit_length()-1
                s = 1 << ((i+x) % n)
                if available & s:
                    p[i] = x
                    visit(i+1, unused ^ bit, available ^ s)
        visit(1, full ^ 1, full ^ 1)
        if n < 13:
            assert observed == nearest
        # Check all ordinary inversion values for the predicted equality boards.
        for w in nearest:
            assert len({(i+x) % n for i, x in enumerate(w)}) == n
            assert sum(outgoing_counts(minimum_lift(w))) == h+1
            assert n*inversions(w)-sum((v-i)**2 for i, v in enumerate(w)) == n*(h-1)
        if n == 13:
            # Any equality word uses all h+1 distinct edges of a minimum cover.
            # Directly permute their temporal order, then filter the endpoint.
            from itertools import permutations
            for order in permutations(range(h+1)):
                v = list(range(n))
                for j in order:
                    v[j], v[j+1] = v[j+1], v[j]
                if len({(i+x) % n for i, x in enumerate(v)}) == n:
                    for t in range(n):
                        observed.add(tuple((v[(i-t) % n]+t) % n for i in range(n)))
            assert observed == nearest
        print("Size", n, "complete sums", count*n, "nearest to identity", len(observed), flush=True)


def cutoff():
    costs = maximum_half_costs(150)
    last = 0
    # (836) already covers every odd size from 1,443 onward.
    for n in range(21, 1443, 2):
        h = n//2
        top = h*(h+1)
        cap = (top+4)//3
        allowance = min(Fraction(16*n+204, 9), Fraction(67*n+1059, 45))
        q = (top+allowance-3*(cap+1)).__floor__()
        extra = 3*(q-h)-h-1
        if extra < 0:
            continue
        r = 1+isqrt(2*extra+1)
        if r > 3 and (r > h-12 or top-h+costs[r] >= 3*(cap+1)):
            last = n
    assert last == 1283
    print("Last odd size outside the complete-diagonal half-interval test", last, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cone_controls()
    complete_controls()
    cutoff()
