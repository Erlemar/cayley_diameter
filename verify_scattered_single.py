"""Four-turn cap for exactly one label leaving a half, with all four depths arbitrary.

Pass executables built from two_cut_census.cpp and linear_packet.cpp (C++17, -O3).
"""
from functools import lru_cache
from itertools import product
from random import Random
import subprocess
import sys

from verify_one_offset_intervals import linear_radius, target
from verify_shifted_endpoints import inverse, reflected
from verify_triple_tiles import turn


def pivot_cost(distance):
    d = abs(distance)
    return d // 3 + d % 3


def bridges():
    for u in range(3):
        yield (u, 0), (0, 2-u)
        yield (0, u), (2-u, 0)


def depth_types(w):
    # Each interval in this list is traversed in steps of three.
    result = [(0, 0, 'L'), (1, 1, 'L'), (w-2, w-2, 'R'), (w-1, w-1, 'R')]
    for low in range(2, 5):
        high = w-3 - (w-3-low) % 3
        if low <= high:
            result.append((low, high, 'I'))
    return result


@lru_cache(None)
def costs(side, source, target_site):
    return tuple(pivot_cost(source - pair[side][0]) + pivot_cost(target_site - pair[side][1])
                 for pair in bridges())


def class_profiles(w, side):
    for s, t in product(depth_types(w), repeat=2):
        front = costs(side, s[0], t[0])
        back = costs(side, w-1-s[0], w-1-t[0])
        steps = (s[1]-s[0]+t[1]-t[0]) // 3
        yield front, back, steps, (s[2]=='R')+(t[2]=='R'), (s[2]=='I')+(t[2]=='I')


def minimum_sum(left, right):
    return min(a+b for a, b in zip(left, right))


def uniform_price(n):
    a, b = n//2, (n+1)//2
    current = extending = 0
    for f, g, z, r, i in class_profiles(a, 0):
        for x, y, t, s, j in class_profiles(b, 1):
            left, right = minimum_sum(f, x), minimum_sum(g, y)
            near_right, interior = r+s, i+j
            terms = ((right, 2*(4-near_right)), (left+z+t, 2*(near_right+interior)),
                     ((left+right)//2, 4))
            current = max(current, min(value for value, _ in terms))
            extending = max(extending, min(value for value, slope in terms if slope <= 4))
    base = 1+linear_radius(a-1)+linear_radius(b-1)
    return current+base, extending+base


def compose(f, g):
    return tuple(f[j] for j in g)


@lru_cache(None)
def transports(w, start, end):
    """Induced core orders for shortest single-label trips, each checked by literal turns."""
    raw = list(range(w-1))
    raw.insert(start, -1)
    orders = set()

    def visit(x, point, remaining):
        if not remaining:
            assert x[end] == -1
            orders.add(tuple(v for v in x if v >= 0))
            return
        for j in range(max(0, point-3), min(w-3, point+1)):
            for sign in (1, -1):
                following = j + (point-j-sign) % 4
                if pivot_cost(following-end) > remaining-1:
                    continue
                y = x.copy()
                turn(y, sign*(j+1))
                assert y[following] == -1
                visit(y, following, remaining-1)

    visit(raw, start, pivot_cost(end-start))
    assert orders
    return sorted(orders)


def command_lines(args):
    return subprocess.run(args, check=True, text=True, capture_output=True).stdout.splitlines()


def tail_orders(census, w, least):
    rows = {}
    for line in command_lines([census, str(w), '0', '--tail', str(least)]):
        if line.startswith('order '):
            price, *order = map(int, line.split()[1:])
            rows.setdefault(price, set()).add(tuple(order))
    return rows


def build_tails(census, packet):
    tails = {}
    for w in (9, 10):
        for price, orders in tail_orders(census, w, linear_radius(w)-1).items():
            tails[w, price%2] = orders
    short = tail_orders(census, 7, 8)[8]
    superset = set()
    words = command_lines([packet, '--right-extremes', '13'])
    assert len(words) == 28 and len(short) == 11
    for line in words:
        name, *tokens = line.split()
        word = tuple(map(int, tokens))
        assert name=='placement' and len(word)==19
        for core in short:
            x = list(core) + list(range(7, 13))
            for move in reversed(word):
                turn(x, -move)
            superset.add(tuple(x))
    tails[13, 1] = {x for x in superset if inverse(x) in superset and reflected(x) in superset
                    and reflected(inverse(x)) in superset}
    assert [len(tails[key]) for key in ((9,1),(10,0),(10,1),(13,1))] == [8,9,485,53]
    return tails


def signed_max(w, sign):
    d = linear_radius(w)
    return d-(d-sign)%2


def check_classes(n, tails):
    a, b = n//2, (n+1)//2
    cap = target(n)

    @lru_cache(None)
    def necessary(w, sign, start, end, before, after, other_boundary):
        if other_boundary:
            start, end = w-1-start, w-1-end
        high = tails[w-1, sign]
        sources, targets = transports(w, start, before), transports(w, end, after)
        backwards = inverse(sources[0])
        candidates = {compose(targets[0], compose(h, backwards)) for h in high}
        for s in sources:
            for t in targets:
                inv = inverse(t)
                candidates = {u for u in candidates if compose(inv, compose(u, s)) in high}
                if not candidates:
                    return set()
        return {reflected(u) for u in candidates} if other_boundary else candidates

    def verify(depth, signs, radii):
        possible = [None, None]
        for opposite in (False, True):
            d = tuple(w-1-i for i, w in zip(depth,(a,a,b,b))) if opposite else depth
            for pair in bridges():
                endpoint = pair[0]+pair[1]
                toll = 1+sum(pivot_cost(i-j) for i,j in zip(d,endpoint))
                bound = toll+sum(radii)
                if bound <= cap:
                    return
                if bound > cap+2:
                    continue
                for i, w in enumerate((a,b)):
                    group = necessary(w,signs[i],*depth[2*i:2*i+2],*pair[i],opposite)
                    possible[i] = group if possible[i] is None else possible[i] & group
                    if not possible[i]:
                        return
        raise AssertionError((n, depth, signs, possible))

    count = 0
    for s, t, u, v in product(range(a), range(a), range(b), range(b)):
        first = minimum_sum(costs(0,s,t),costs(1,u,v))
        second = minimum_sum(costs(0,a-1-s,a-1-t),costs(1,b-1-u,b-1-v))
        price = 1+min(first, second)
        if price+linear_radius(a-1)+linear_radius(b-1) <= cap:
            continue
        for p, q in product(range(2), repeat=2):
            radii = (signed_max(a-1,p), signed_max(b-1,q))
            if price+sum(radii) > cap:
                verify((s,t,u,v), (p,q), radii)
                count += 1
    return count


def check_bridge_words():
    rng = Random(20261123)
    checked = 0
    for n in (21,22,28,63):
        a, b = n//2, (n+1)//2
        for u in range(3):
            for backwards in (False, True):
                left, right = rng.sample(range(a),a), rng.sample(range(a,n),b)
                core = left+right
                start = a-u-1
                slots = (a-1-u, a, a-1, a+2-u)
                if backwards:
                    slots = (slots[2],slots[3],slots[0],slots[1])
                first, second = core[slots[0]], core[slots[1]]
                turn(core, (-1 if backwards else 1)*(start+1))
                assert core[slots[2]]==second and core[slots[3]]==first
                assert [x for x in core[:a] if x!=second]==[x for x in left if x!=first]
                assert [x for x in core[a:] if x!=first]==[x for x in right if x!=second]
                checked += 1
    return checked


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('Pass the two_cut_census and linear_packet executables.')
    constants = (12,15,15,17,19,14)
    for n in range(20,32):
        exact, onward = uniform_price(n)
        assert exact == onward
        assert 3*onward == n*n//4-n//2+constants[n%6]
    for n in range(20,56):
        assert (n*n//4-n//2+constants[n%6])//3 <= target(n) or n in (20,21,22,28)
    assert uniform_price(1000) == (83173,83173)
    tails = build_tails(*sys.argv[1:])
    counts = [check_classes(n, tails) for n in (21,22,28)]
    assert counts == [70,265,44]
    print(f'Closed all {counts} depth and parity choices at 21, 22 and 28 sites.')
    print(f'Checked {check_bridge_words()} labeled boundary turns. The 1,000-site upper bound is 83,173.')
