"""Lower bounds for sorting a half-turn with all neighboring pairs interchanged.

The prefix must already place some six consecutive target labels by move n-3.
The suffix may move every label again. All permutations use fixed circular sites.
"""
from bisect import bisect_left
from collections import deque
from functools import cache

from wrapped4_alternating import alternating_word
from wrapped4_general import minimum_lift


def adjacent_distance(p):
    """Count the inversions of a minimum affine lift in one period."""
    n = len(p)
    seen = []
    total = 0
    for v in minimum_lift(p):
        at = bisect_left(seen, v)
        total += len(seen) - at + bisect_left(seen, v-n)
        seen.insert(at, v)
    return total


@cache
def local_errors():
    """Four adjacent swaps around the distinguished edge between sites -1 and 0."""
    root = tuple(range(8))
    length = {root: 0}
    queue = deque([root])
    while queue:
        p = queue.popleft()
        if length[p] == 4:
            continue
        for j in range(7):
            q = list(p)
            q[j], q[j+1] = q[j+1], q[j]
            q = tuple(q)
            if q not in length:
                length[q] = length[p]+1
                queue.append(q)
    return tuple(length.items())


def ideal(n, k, touched):
    m = n-6
    old = list(range(m))
    for i in range(touched-3, m-1, 2):
        old[i], old[i+1] = old[i+1], old[i]
    b = n//2-k
    return old[b:] + old[:b] + list(range(m, n))


def residual_lower(n, k, touched, spare):
    base = ideal(n, k, touched)
    m = n-6
    zone = [i % m for i in range(-4, 4)]
    lower = adjacent_distance(base)-spare
    for permutation, length in local_errors():
        if length > spare:
            continue
        y = base.copy()
        for pos, j in zip(zone, permutation):
            y[pos] = base[zone[j]]
        lower = min(lower, adjacent_distance(y) - (spare-length))
    return lower


def lower_bound(n):
    """Least full length permitted by the adjacent lower bounds and even parity."""
    best = n*n
    for first in (n-4, n-3):
        for touched in (3, 4):
            for k in range(7):
                spare = touched + 3*(first-n+3) - (k-3)**2
                if spare < 0:
                    continue
                residual = residual_lower(n, k, touched, spare)
                full = first + (residual+2)//3
                best = min(best, full + full % 2)
    return best


def paired_input(n, touched):
    swaps = list(range(n))
    for j in range(touched-3, n+touched-3, 2):
        i, h = j % n, (j+1) % n
        swaps[i], swaps[h] = swaps[h], swaps[i]
    return [swaps[(i+n//2) % n] for i in range(n)]


def parity_length(d):
    return d//3 + d%3


def error_ball(n):
    """Yield all distinct (matching, residual) candidates and both lower bounds."""
    m = n-6
    for touched in (3, 4):
        x = paired_input(n, touched)
        emitted = set()
        inverse = [0]*n
        for i, v in enumerate(x):
            inverse[v] = i
        for k in range(7):
            spare = touched-(k-3)**2
            if spare < 0:
                continue
            root = tuple(ideal(n, k, touched))
            seen = {root}
            queue = deque([(root, 0)])
            while queue:
                y, depth = queue.popleft()
                if y not in emitted:
                    emitted.add(y)
                    relative = tuple(inverse[v] for v in y)
                    first = parity_length(adjacent_distance(relative))
                    if first <= n-3:
                        yield relative, y, first, parity_length(adjacent_distance(y))
                if depth == spare:
                    continue
                for i in range(m):
                    j = (i+1) % m
                    z = list(y)
                    z[i], z[j] = z[j], z[i]
                    z = tuple(z)
                    if z not in seen:
                        seen.add(z)
                        queue.append((z, depth+1))


def bounded_lifts(p, cap):
    """A cap-turn path moves one site by at most 3*cap and all sites by 6*cap."""
    n = len(p)
    choices = []
    for i, v in enumerate(p):
        residue = (v-i) % n
        start = residue-(3*cap//n+1)*n
        values = [a for a in range(start, 3*cap+1, n) if abs(a) <= 3*cap]
        choices.append(sorted(values, key=abs))
    if any(not options for options in choices):
        return
    allowed = 6*cap-sum(abs(options[0]) for options in choices)
    w = [0]*n
    def assign(i, spare, displacement):
        if i == n:
            if displacement == 0:
                yield tuple(w)
            return
        for d in choices[i]:
            extra = abs(d)-abs(choices[i][0])
            if extra > spare:
                break
            w[i] = i+d
            yield from assign(i+1, spare-extra, displacement+d)
    yield from assign(0, allowed, 0)


def within_cap(p, cap):
    n = len(p)
    @cache
    def search(w, length, left):
        if length == 0:
            return True
        extended = w + tuple(n+v for v in w[:3])
        for i in range(n):
            a, b, c, d = extended[i:i+4]
            turns = (((b,c,d,a), (a>b)+(a>c)+(a>d)),
                     ((d,a,b,c), (a>d)+(b>d)+(c>d)))
            for window, descents in turns:
                child_length = length+3-2*descents
                if child_length > 3*(left-1):
                    continue
                child = list(w)
                for j, v in enumerate(window, i):
                    child[j % n] = v-(n if j >= n else 0)
                if search(tuple(child), child_length, left-1):
                    return True
        return False
    try:
        for w in bounded_lifts(p, cap):
            length = sum(abs((v-u)//n) for i, u in enumerate(w) for v in w[i+1:])
            if length <= 3*cap and search(w, length, cap):
                return True
        return False
    finally:
        search.cache_clear()


def check_small_failures():
    for n, count in ((22,18), (24,66), (26,7), (30,26)):
        budget = (n*n//4+4)//3
        checked = 0
        for relative, _, first, last in error_ball(n):
            if first+last > budget:
                continue
            cap = min(n-3, budget-last)
            cap -= (cap-first) % 2
            assert not within_cap(relative, cap)
            checked += 1
        assert checked == count
        print(n, "exhausted", checked, "possible prefix endpoints", flush=True)


def check_early_words():
    witnesses = [
        (16,3,13, (-2,-15,8,6,5,-1,-2,16,14,11,9,-12,8,-3,-4,-1,-5,7,-5,3,2,-6)),
        (18,4,15, (-18,-4,-1,17,-6,-8,-9,12,15,7,-9,-10,13,12,11,-3,-4,
                   7,-4,2,1,6,-9,6,-4,-9,6,5)),
        (20,3,16, (-2,-19,10,8,6,-3,-20,-4,-1,18,13,16,11,14,9,12,-5,-2,
                   -6,-7,5,-2,-8,-5,11,-8,11,-8,6,4,1,-9,7,4)),
        (28,4,25, (-5,-2,-27,-7,-9,-4,-6,3,-28,25,-11,-13,-14,-16,18,21,24,
                   -2,-27,17,20,23,15,18,21,-8,-5,-2,-10,-7,-4,-11,-8,-12,-9,
                   -13,-10,7,-4,6,-14,-11,-15,-12,-9,6,3,1,-9,6,4,-16,19,18,
                   -15,-12,-9,18,15,-13,-10,7,-14,-11,-16,-13)),
    ]
    for n, touched, prefix, word in witnesses:
        p = paired_input(n, touched)
        for step, turn in enumerate(word, 1):
            cells = [(abs(turn)-1+j) % n for j in range(4)]
            old = [p[i] for i in cells]
            for j, i in enumerate(cells):
                p[i] = old[(j+(1 if turn>0 else -1)) % 4]
            if step == prefix:
                assert p[-6:] == list(range(n-6, n)) and prefix <= n-3
        assert p == list(range(n)) and len(word) <= (n*n//4+4)//3


def replay(n):
    """Check a physical word within the conjectured cap and the first six fixed."""
    t = n//2
    x = [(i+t+(1 if i%2 == 0 else -1)) % n for i in range(n)]
    word = alternating_word(t, t-1)
    first = None
    for step, move in enumerate(word, 1):
        sites = [(abs(move)-1+i) % n for i in range(4)]
        values = [x[i] for i in sites]
        delta = 1 if move > 0 else -1
        for j, site in enumerate(sites):
            x[site] = values[(j+delta) % 4]
        if first is None and any(all(x[v % n] == v % n for v in range(i, i+6))
                                 for i in range(n)):
            first = step
    assert x == list(range(n)) and len(word) <= (t*t+4)//3
    return len(word), first


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this verifier with assertions enabled.")
    check_early_words()
    check_small_failures()
    assert min(first+last for _, _, first, last in error_ball(32)) == 88
    for n in range(16, 124, 2):
        bound = lower_bound(n)
        cap = (n*n//4+4)//3
        length, first = replay(n)
        if n >= 34:
            assert bound > cap
        assert first >= n-3 - ((20-n//2)//3)
        if bound > cap:
            assert first > n-3
        print(n, "early lower", bound, "cap", cap, "word", length,
              "first six fixed", first, flush=True)
