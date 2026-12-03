"""Verify the six-site block bound and optionally replay physical sorting words.

The C++ companion checks the price of a moving block against a shorter block.
This program recomputes the fixed-block preparations directly in S_6.
"""
import argparse
from collections import deque
from functools import cache
from itertools import permutations, product
from random import Random

from verify_six_block_bound import ORDERS, RANK
from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords, arc_data
from wrapped4_blocks import exchange
from wrapped4_general import shifted


def inversions(p):
    return sum(x > y for j, x in enumerate(p) for y in p[j+1:])


def parity_bound(t):
    return t//3 + t%3


def local_edges(p):
    for j in range(3):
        for sign in (-1, 1):
            move = sign*(j+1)
            right = list(p)
            turn(right, move)
            left = tuple(j+(x-j+sign)%4 if j <= x < j+4 else x for x in p)
            yield RANK[tuple(right)], False, move
            yield RANK[left], True, move


EDGES = tuple(tuple(local_edges(p)) for p in ORDERS)
INV = tuple(map(inversions, ORDERS))


@cache
def distances(root):
    dist = bytearray([255])*720
    dist[root] = 0
    queue = deque([root])
    while queue:
        i = queue.popleft()
        for j, _, _ in EDGES[i]:
            if dist[j] == 255:
                dist[j] = dist[i]+1
                queue.append(j)
    return dist


@cache
def residuals(e):
    items = []
    for high in permutations(range(e)):
        for low in permutations(range(6-e)):
            root = RANK[tuple(6-e+x for x in high)+low]
            items.append((root, high, low, inversions(high), inversions(low)))
    return items


def price_options(e, high_sign, low_sign):
    for root, high, low, a, b in residuals(e):
        cost = parity_bound(14+high_sign+a) + parity_bound(14+low_sign+b)
        yield cost, root, high, low


def local_word(i, root):
    d = distances(root)
    front, back = [], []
    while i != root:
        j, left, move = next(edge for edge in EDGES[i] if d[edge[0]]+1 == d[i])
        (back if left else front).append(move)
        i = j
    return front, back[::-1]


def check_prices():
    worst = []
    for e in range(7):
        extreme = [0]*720
        for hp, lp in product(range(2), repeat=2):
            best = [100]*720
            for charge, root, _, _ in price_options(e, hp, lp):
                best = [min(old, v+charge) for old, v in zip(best, distances(root))]
            extreme = list(map(max, extreme, best))
        values = [3*k-e*(6-e)-36 for k in extreme]
        worst.append(max(values))
        if e in (0, 6):
            assert {i for i in range(720) if values[i] > 12} == {
                i for i, v in enumerate(INV) if v >= 14}
        if e == 3:
            assert all(values[i] <= -6 for i, v in enumerate(INV) if v >= 14)
        ordinary_root = residuals(e)[0][0]
        solo = 3*max(distances(ordinary_root))-e*(6-e)
        assert solo == (18, 13, 7, 6, 7, 13, 18)[e]
    assert worst == [15, 7, 1, 0, 1, 7, 15]
    print("Threefold charges for two assigned movers, by offset:", worst)


def chart_events(pi, offsets, weights=None):
    """Use zero-width halves as markers. The second gathering runs backwards."""
    if weights is None:
        weights = [6]*len(pi)
    source, target_bins, selected, sizes = [], [None]*len(pi), set(), {}
    for i, j in enumerate(pi):
        if i == j:
            high, low = (i, 'H'), (i, 'L')
            source.extend((high, low))
            target_bins[j] = (low, high)
            sizes[high], sizes[low] = offsets[i], weights[i]-offsets[i]
            selected.add(high)
        else:
            mover = (i, 'M')
            source.append(mover)
            target_bins[j] = (mover,)
            assert weights[i] == weights[j] == 6
            sizes[mover] = 6
            if i < j:
                selected.add(mover)
    target = [v for group in target_bins for v in group]

    def gather(order, wanted):
        current = order[:]
        placed = 0
        for v in wanted:
            j = current.index(v)
            pos = placed+sum(sizes[u] for u in current[:j])
            for u in reversed(current[:j]):
                pos -= sizes[u]
                yield pos, u, v
            current.pop(j)
            placed += sizes[v]

    b = sum(sizes[v] for v in selected)
    front = list(gather(source, (v for v in target if v in selected)))
    back = list(gather(target, (v for v in source if v not in selected)))
    return b, sizes, front+[(at+b, v, u) for at, u, v in reversed(back)]


def contacts(pi, events):
    movers = {i for i, j in enumerate(pi) if i != j}
    sides = {(i, half): set() for i, j in enumerate(pi) if i == j for half in 'HL'}
    edges = set()
    for _, u, v in events:
        if u[1] == v[1] == 'M':
            edge = frozenset((u[0], v[0]))
            assert edge not in edges
            edges.add(edge)
        elif (u[1] == 'M') != (v[1] == 'M'):
            half, mover = (v, u) if u[1] == 'M' else (u, v)
            assert mover[0] not in sides[half]
            sides[half].add(mover[0])
    p = sum(i < j for i, j in enumerate(pi))
    for i, j in enumerate(pi):
        if i == j:
            hi, lo = sides[i, 'H'], sides[i, 'L']
            assert hi == movers-lo and len(lo) == p
    return sides, edges


def assign(sides, served):
    owner = {}

    def augment(token, seen):
        for i in sorted(sides[token]-seen):
            seen.add(i)
            if i not in owner or augment(owner[i], seen):
                owner[i] = token
                return True
        return False

    for i in served:
        for half in 'HL':
            assert augment((i, half), set())
    return {v: k for k, v in owner.items()}


def allowance(t):
    return 15*(t//3) + (0, 1, 7)[t%3]


def estimate(r, f, p, h, z, b):
    m = r-f
    unserved = max(0, f-min(p, m-p))
    t = abs(b-6*p-3*f)
    return (allowance(t)+6*unserved-3*min(unserved, t//3)
            -18*h-36*z-(b-3*r)**2)


def check_charts():
    count = 0
    for r in range(2, 8):
        for pi in permutations(range(r)):
            f = sum(i == j for i, j in enumerate(pi))
            m = r-f
            pos, _, levels, crossings = arc_data(pi, [6]*r)
            p, h, z = len(pos), len(levels), len(crossings)
            fixed = [i for i, j in enumerate(pi) if i == j]
            offsets = {i: 3 for i in fixed}
            _, _, events = chart_events(pi, offsets)
            sides, edges = contacts(pi, events)
            assert len(edges) == p*(m-p)-(m+h)//2-z
            assign(sides, fixed[:min(p, m-p)])
            if 2*f <= m:
                for b in range(6*p, 6*(p+f)+1):
                    if estimate(r, f, p, h, z, b) > 3:
                        assert not h and not z and abs(b-3*r) == 3 and f
            count += 1
    print("Checked the contact graph and the parameter bound on", count, "coarse orders")


def physical_word(pi, orders, b, tables):
    r, n = len(pi), 6*len(pi)
    fixed = [i for i, j in enumerate(pi) if i == j]
    f, m = len(fixed), r-len(fixed)
    pos, _, levels, crossings = arc_data(pi, [6]*r)
    p, h, z = len(pos), len(levels), len(crossings)
    served = fixed[:min(p, m-p)]
    delta = b-6*p-3*f
    assert abs(delta) <= 3*f
    offsets = {i: 3 for i in fixed}
    change_order = [i for i in fixed if i not in served]+served
    corner = 2*f <= m and h == z == 0 and abs(b-3*r) == 3
    if corner:
        change_order.sort(key=lambda i: INV[orders[i]] >= 14)
    left = abs(delta)
    for i in change_order:
        step = min(3, left)
        offsets[i] += step*(1 if delta >= 0 else -1)
        left -= step
    assert not left
    actual_b, sizes, events = chart_events(pi, offsets)
    assert b == actual_b
    sides, edges = contacts(pi, events)
    assigned = assign(sides, served)
    extra_pair = None
    if corner and f == 1 and m >= 4:
        i = fixed[0]
        half = (i, 'H' if offsets[i] else 'L')
        mover, extra_pair = next((j, edge) for j in sides[half] for edge in edges if j not in edge)
        assigned = {half: mover}

    reservations = {frozenset((half, (i, 'M'))) for half, i in assigned.items()}
    delayed = set(assigned.values())
    if extra_pair:
        reservations.add(frozenset((i, 'M') for i in extra_pair))
        delayed.update(extra_pair)
    residual, front, back = {}, [], []
    for i, j in enumerate(pi):
        initial = ORDERS[orders[i]]
        if i != j:
            residual[i, 'M'] = initial
            if i not in delayed:
                front.extend(shifted(tables.word(initial, 0, 12), 6*i, n))
                residual[i, 'M'] = tuple(range(6))
            continue
        e = offsets[i]
        if i in served:
            # A vacant half in the exceptional case reserves no physical mover.
            signs = [INV[orders[assigned[i, s]]]%2 if (i, s) in assigned else 0 for s in 'HL']
            _, root, high, low = min(price_options(e, *signs),
                                    key=lambda v: v[0]+distances(v[1])[orders[i]])
        else:
            root, high, low, _, _ = residuals(e)[0]
        a, c = local_word(orders[i], root)
        front.extend(shifted(a, 6*i, n))
        back.extend(shifted(c, b+6*j, n))
        residual[i, 'H'], residual[i, 'L'] = high, low
    middle = []
    for at, u, v in events:
        pair = frozenset((u, v))
        if pair in reservations:
            a, c = residual[u], residual[v]
            local = tuple(len(c)+x for x in a)+c
            middle.extend(shifted(tables.word(local, 0, 12), at, n))
            residual[u], residual[v] = tuple(range(len(a))), tuple(range(len(c)))
            reservations.remove(pair)
        else:
            middle.extend(exchange(at, sizes[u], sizes[v], n))
    assert not reservations and all(tuple(sorted(s)) == s for s in residual.values())
    word = front+middle+back
    state = [(b+6*j+v)%n for i, j in enumerate(pi) for v in ORDERS[orders[i]]]
    for move in word:
        turn(state, move, True)
    assert state == list(range(n))
    assert 3*len(word) <= 9*r*r+estimate(r, f, p, h, z, b)
    if 2*f <= m and not (r == 3 and corner):
        assert len(word) <= 3*r*r+1
    return len(word)


def check_words(tables):
    rng = Random(630031)
    count = moves = 0
    hard = [i for i, v in enumerate(INV) if v >= 14]
    for r in range(3, 13):
        for trial in range(28):
            pi = list(range(r))
            if trial%4:
                active = rng.sample(range(r), rng.randint(2, r))
                targets = active[:]
                rng.shuffle(targets)
                for i, j in zip(active, targets):
                    pi[i] = j
            else:
                # Reciprocal neighboring movers force h=z=0.
                for i in range(0, r-2, 2):
                    pi[i], pi[i+1] = pi[i+1], pi[i]
            p = sum(i < j for i, j in enumerate(pi))
            f = sum(i == j for i, j in enumerate(pi))
            b = rng.randint(6*p, 6*(p+f)) if trial%4 else 3*r+(-3 if trial%8 else 3)
            orders = [rng.choice(hard) if trial%8 == 0 else rng.randrange(720) for _ in pi]
            moves += physical_word(pi, orders, b, tables)
            count += 1
    print("Replayed", count, "physical sorting words with", moves, "quarter-turns")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', help='directory with the twelve-site offset-zero table')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_prices()
    check_charts()
    if args.tables:
        check_words(TwelveSiteWords(args.tables))
