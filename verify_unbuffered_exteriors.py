"""Check the outer rotations of every unbuffered nine-site-bin family."""
from functools import cache
from itertools import combinations, product
from random import Random

import numpy as np

from verify_stable_rate import ordered_band_bound
from wrapped4_exchange_intervals import (
    BLANK_ORDERS, ORDERS, SHAPES, TWIST, NineSiteBank, cost, flat, move_to_front,
)
from wrapped4_irregular_marked_triples import representatives


@cache
def same_sign_pairs(length, used, distance):
    groups = (length+distance-1)//distance
    size, extra = divmod(used, groups)
    partition = groups*size*(size-1)//2+size*extra
    ranks = sum(max(0, used-k-k*(length-used)//(distance-k)) for k in range(1, min(used, distance)))
    lags = sum(max(0, 2*used-length-j) for j in range(1, min(length, distance)))
    return max(partition, ranks, lags)


def check_histograms():
    for m in range(4, 13):
        n = 9*m
        cap = (n*n//4+4)//3
        offsets = set()
        for b in range(3*(m-1)):
            for a in range(n):
                v = min((a-b) % n, (b-a) % n)
                if not v:
                    continue
                pairs = min(same_sign_pairs(v, j, v)+same_sign_pairs(n-v, 6*m-j, v)
                            for j in range(max(0, 6*m+v-n), min(v, 6*m)+1))
                upper = (a*(n-a)-3*m-pairs+ordered_band_bound(a)+ordered_band_bound(n-a-1))//3
                if upper > cap:
                    offsets.add((b, a))
        assert offsets == ({(8, a) for a in range(13, 18)} if m == 4 else set())

    exceptions = set()
    for n in range(21, 117, 3):
        for m in range(2, (n-3)//9+1):
            fixed = n-3*m
            for b in range(3*(m-1)):
                for a in range(n):
                    v = min((a-b) % n, (b-a) % n)
                    if v == 0:
                        continue
                    pairs = min(same_sign_pairs(v, j, v)+same_sign_pairs(n-v, fixed-j, v)
                                for j in range(max(0, fixed+v-n), min(v, fixed)+1))
                    upper = (a*(n-a)-(fixed+1)//2-pairs+ordered_band_bound(a)
                             +ordered_band_bound(n-a-1))//3
                    if upper > (n*n//4+4)//3:
                        exceptions.add((n, m, b, a))
    assert len(exceptions) == 12 and {(n, m) for n, m, _, _ in exceptions} == {(21, 2)}


def exterior_fees(g, selected, quota, blank_counts=None):
    """Split all interpacket exchanges by which of the two slots controls their cost."""
    m = len(g)
    if blank_counts is None:
        blank_counts = [6]*m
    fees = np.zeros((2, m, 6), dtype=int)
    constant = 0
    packets = [(i, g[i] if kind == 0 else i, kind, width, i in selected if kind == 0 else kind == 1)
               for i in range(m) for kind, width in enumerate((3, quota[i], blank_counts[i]-quota[i])) if width]
    for first, second in combinations(packets, 2):
        i, k, t, width, low = first
        j, h, u, other_width, other_low = second
        def exchanges(front_first, rear_first):
            if low == other_low:
                return int(front_first != rear_first)
            return int(front_first != low)+int(rear_first == low)
        price = cost(width, other_width)
        if i != j and k != h:
            constant += price*exchanges(i < j, k < h)
            continue
        for slot, order in enumerate(ORDERS):
            before = order.index(t) < order.index(u)
            if i == j and k == h:
                assert low != other_low
                fees[0, i, slot] += price*(before != low)
                fees[1, k, slot] += price*(before == low)
            elif i == j:
                fees[0, i, slot] += price*exchanges(before, k < h)
            else:
                fees[1, k, slot] += price*exchanges(i < j, before)
    return constant, fees


class SmallExterior:
    def __init__(self):
        self.line = NineSiteBank()

    @cache
    def distances(self, e):
        result = np.zeros((84, 6, 720, 6), dtype=np.int16)
        for i, shape in enumerate(SHAPES):
            blanks = tuple(sorted(set(range(9))-set(shape)))
            marks = [tuple(shape[t] for t in permutation) for permutation in ORDERS]
            rows = [tuple(blanks[t] for t in permutation) for permutation in BLANK_ORDERS]
            for slot, order in enumerate(ORDERS):
                result[i, slot] = [[self.line.dist[flat((mark, row[:e], row[e:])[k] for k in order)]
                                    for mark in marks] for row in rows]
        return result

    @cache
    def matrices(self, e, front, rear):
        counts = self.distances(e)
        first = np.min(counts+np.array(front)[None, :, None, None], axis=1)
        last = np.min(counts+np.array(rear)[None, :, None, None], axis=1)
        return representatives(np.min(first[:, :, :, None]+last[:, :, None, :], axis=1))

    def bound(self, g, selected, quota):
        constant, fees = exterior_fees(g, selected, quota)
        letters = [self.matrices(e, tuple(fees[0, i]), tuple(fees[1, i]))
                   for i, e in enumerate(quota)]
        current = letters[0]
        i = g[0]
        while i:
            joined = np.stack([(x[:, :, None]+y[t][None, :, :]).min(axis=1)
                               for x, y, t in product(current, letters[i], TWIST)])
            current = representatives(joined)
            i = g[i]
        return constant+int(np.stack(current)[:, np.arange(6), TWIST].min(axis=-1).max())


def check_fees(g, selected, quotas, rng):
    constant, fees = exterior_fees(g, selected, quotas)
    panels = [[], []]
    is_lower = set()
    slot_cost = 0
    # Use unique packet labels of the right width. Check the full labeled middle.
    for side in range(2):
        for i, e in enumerate(quotas):
            j = i if side == 0 else g.index(i)
            moving = tuple(range(9*j, 9*j+3))
            low = tuple(range(9*i+3, 9*i+3+e))
            high = tuple(range(9*i+3+e, 9*i+9))
            if j in selected:
                is_lower.add(moving)
            if low:
                is_lower.add(low)
            slot = rng.randrange(6)
            slot_cost += fees[side, i, slot]
            for k in ORDERS[slot]:
                packet = (moving, low, high)[k]
                if packet:
                    panels[side].append(packet)
    front, rear = panels
    want_low = [p for p in rear if p in is_lower]
    want_high = [p for p in front if p not in is_lower]
    assert len(move_to_front(front, want_low))+len(move_to_front(rear, want_high)) == constant+slot_cost


def main():
    check_histograms()
    rng = Random(12387)
    bank = SmallExterior()
    for g in ([1, 2, 0], [2, 0, 1]):
        quotas = [(0, (), 0), (1, (), 0), (2, (), 0)]
        expected = [49, 55, 61]
        if g[0] == 1:
            quotas += [(3, (0,), 0), (4, (0,), 1)]
            expected += [55, 59]
        for (b, selected, slot), value in zip(quotas, expected):
            fixed = [0]*3
            fixed[slot] = b % 3
            assert bank.bound(g, selected, fixed) == value <= 62
            for _ in range(30):
                check_fees(g, selected, fixed, rng)
    print('All exterior histogram and 27-site packet bounds passed, including 240 labeled middle checks.')


if __name__ == '__main__':
    main()
