"""Independent circular adjacent BFS and checks of (585)--(590) and (594)."""
from collections import deque
from functools import lru_cache
from itertools import combinations
from math import factorial, isqrt


def cycles(board):
    visited = set()
    result = []
    for i in range(len(board)):
        if i in visited:
            continue
        orbit = []
        while i not in visited:
            visited.add(i)
            orbit.append(i)
            i = board[i]
        result.append(orbit)
    return result


def q_value(p):
    inversions = sum(a > b for i, a in enumerate(p) for b in p[i+1:])
    return sum(abs(j-i) for i, j in enumerate(p)) - inversions


def circle_length(n, a, b):
    return min((a-b) % n, (b-a) % n)


@lru_cache(maxsize=None)
def shape_numerator(n, fixed):
    travel = sum(circle_length(n, a, b) for a, b in combinations(fixed, 2))
    f = len(fixed)
    return n*f*f - 4*travel - (n % 2)*f


@lru_cache(maxsize=None)
def shift_penalty(n, f, a):
    loss = [n*n//4 - s*(n-s) for s in range(n)]
    return min(n*d - f*loss[(s-a) % n] for s, d in enumerate(loss))


def prescribed_loss(n, sites, shift=0):
    numerator = shape_numerator(n, sites) + 2*shift_penalty(n, len(sites), shift)
    return (numerator + 2*n - 1) // (2*n)


@lru_cache(maxsize=None)
def forced_loss(n, fixed, b):
    counts = [sum((i+d) % n in fixed for i in fixed) for d in range(b+1)]
    return n*len(fixed) + sum((n-2*d)*counts[d] for d in range(1, b)) - b*counts[b]


def even_rank_maximum(n, rank):
    h = n//2
    if rank <= h:
        return rank*(n-rank)
    c = n-rank
    g = 1 if h % 2 == 0 else 2
    return h*h - min(h-c, 1+abs(c-g))


def even_high_rank_witness(n, c):
    h = n//2
    g = 1 if h % 2 == 0 else 2
    if h-c <= 1+abs(c-g):
        b = h
        p = [(i+b) % n for i in range(n)]
        for i in range(h-c):
            p[i], p[i+1] = p[i+1], p[i]
    else:
        b = h-1
        p = [(i+b) % n for i in range(n)]
        if c < g:
            p[0], p[1] = p[1], p[0]
        elif c > g:
            anchors = [2*j*b % n for j in range(c-g+1)]
            assert 2*(len(anchors)-1) < n//g and len(set(anchors)) == len(anchors)
            for j, a in enumerate(anchors):
                p[a] = (anchors[j-1]+b) % n
    assert len(cycles(p)) == c
    return b, p


def odd_fixed_witness(n, f):
    h = n//2
    path = [(-j*h) % n for j in range(f+1)]
    p = [(i+h) % n for i in range(n)]
    for u, v in zip(path, path[1:] + path[:1]):
        p[u] = (v+h) % n
    assert {i for i, v in enumerate(p) if i == v} == set(path[:-1])
    return h, p


def fixed_threshold(n):
    t = n*n//4
    target = (t+4)//3
    need = max(0, (9*t+16*(n-1)+220-27*(target+1))//9+1)
    threshold = 1+isqrt(4*(need-1)) if need else 0
    return threshold, need


def physical_price(n, f, shift=0, error=0):
    """Maximize the canonical-width estimate when f labels match up to total error."""
    t = n*n//4
    base = n*(f*f+(f % 2))-2*(n % 2)*f
    worst = 0
    for s in range(n):
        j = (s-shift) % n
        loss = t-s*(n-s)
        shifted_loss = t-j*(n-j)
        numerator = base + 4*n*loss - 4*f*shifted_loss
        adjacent = t - (numerator+4*n-1)//(4*n) + error
        price = min((45*adjacent+67*n+1046+13*abs(n-2*s))//135,
                    (9*adjacent+16*(n-1)+220)//27)
        worst = max(worst, price)
    return worst


def circular_bfs(n):
    start = tuple(range(n))
    frontier = deque([(start, 0)])
    seen = {start}
    by_fixed, by_rank = {}, {}
    t = n*n//4
    while frontier:
        p, distance = frontier.popleft()
        fixed = tuple(i for i, v in enumerate(p) if i == v)
        f, rank = len(fixed), n-len(cycles(p))
        loss = prescribed_loss(n, fixed)
        assert distance <= t-loss, (p, fixed, distance, loss)
        if f != n:
            assert loss >= (f*f+3)//4
        if n % 2 == 0 and f % 2 == 0:
            extremal = all(v == i or (v-i) % n == n//2 for i, v in enumerate(p))
            assert (distance == t - f*f//4) == extremal, (p, distance)
        by_fixed[f] = max(by_fixed.get(f, 0), distance)
        by_rank[rank] = max(by_rank.get(rank, 0), distance)
        if n <= 7:
            for b in range(1, n):
                v = [(a-b) % n for a in p]
                assert n*q_value(v) >= forced_loss(n, fixed, min(b, n-b))
        if n <= 8:
            offsets = [[] for _ in range(n)]
            for i, v in enumerate(p):
                offsets[(v-i) % n].append(i)
            for a, sites in enumerate(offsets):
                assert distance <= t-prescribed_loss(n, tuple(sites), a)
            if n <= 7:
                for a in range(n):
                    gaps = sorted((circle_length(n, v, (i+a) % n), i) for i, v in enumerate(p))
                    costs, chosen = 0, []
                    for gap, i in gaps:
                        costs += max(0, 2*gap-1)
                        chosen.append(i)
                        assert distance <= t-prescribed_loss(n, tuple(sorted(chosen)), a)+costs
        for i in range(n):
            j = (i+1) % n
            y = list(p)
            y[i], y[j] = p[j], p[i]
            y = tuple(y)
            if y not in seen:
                seen.add(y)
                frontier.append((y, distance+1))
    assert len(seen) == factorial(n)
    for f in range(n % 2, n-1, 2):
        assert by_fixed[f] == t-(f*f+3)//4
    if n % 2 == 0:
        assert all(by_rank[k] == even_rank_maximum(n, k) for k in range(n))
    else:
        h = n//2
        assert all(by_rank[k] == k*(2*h-k) for k in range((h+1)//2+1))
    print(n, 'boards', len(seen), 'maxima by fixed count',
          [by_fixed.get(f) for f in range(n+1)], flush=True)


def main():
    for n in range(2, 10):
        circular_bfs(n)
    for n in range(2, 103):
        t = n*n//4
        if n % 2:
            for f in range(1, n-1, 2):
                b, p = odd_fixed_witness(n, f)
                assert b*(n-b)-q_value([(a-b) % n for a in p]) == t-(f*f+3)//4
        else:
            for c in range(1, n//2+1):
                b, p = even_high_rank_witness(n, c)
                assert b*(n-b)-q_value([(a-b) % n for a in p]) == even_rank_maximum(n, n-c)
    print('All constructive rank and fixed-count witnesses through 102 sites passed.')
    for n in (21, 30, 100, 372, 1000, 1001, 10000, 1000000):
        f, need = fixed_threshold(n)
        assert (f*f+3)//4 >= need and (not f or ((f-1)**2+3)//4 < need)
        print(n, 'four-turn target', (n*n//4+4)//3, 'required adjacent deficit', need,
              'sufficient fixed sites', f)
    for n, f, shift, per_site in ((100,26,0,0), (372,48,0,0), (1000,78,0,0),
                                  (1001,78,0,0), (10000,245,0,0), (1000,80,0,1),
                                  (1000,89,0,5), (1000,104,100,0), (1000,236,200,0)):
        target = (n*n//4+4)//3
        assert physical_price(n, f, shift, f*per_site) <= target
        assert physical_price(n, f-1, shift, (f-1)*per_site) > target
    print('Canonical-width four-turn thresholds passed, including 78 scattered fixed sites at n=1000.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    main()
