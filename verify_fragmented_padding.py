"""Lift a rectangular exchange through arbitrary triples and check the scattered stationary gaps."""
from random import Random

import numpy as np

from verify_stable_rate import ordered_band_bound
from verify_unbuffered_exteriors import same_sign_pairs
from verify_unbuffered_triple_cycles import cycle_plan
from wrapped4_antipodal_thirds import inversions
from wrapped4_exchange_intervals import ExchangePrices, ORDERS, SHAPES, TWIST, check, cost, flat, shifted, undo
from wrapped4_threaded_rectangles import exchange_through_triples, reorder_triples
from wrapped4_scattered_three_blocks import cycles


def quotas(m, p, b, r):
    options = []
    for e in range(b % 3, r+1, 3):
        delta = b-3*(p+m)-e
        if abs(delta) <= 3*m:
            local = 3*cost(e, r-e)-e*(r-e)
            options.append((2*abs(delta)+local, e, delta))
    _, e, delta = min(options)
    return e, ([6 if delta > 0 else 0]*(abs(delta)//3)+[3]*(m-abs(delta)//3))


def scalar_check():
    checked = 0
    for r in (4, 7, 8, 9, 10, 11, 12):
        for m in range(2, 13):
            n = 9*m+r
            for p in range(1, m):
                v = 2*p-m
                if abs(v) > 9:
                    continue
                for u in range(-9, 10):
                    if (n+u) % 2:
                        continue
                    b = (n+u)//2
                    e, q = quotas(m, p, b, r)
                    excess = 6*sum(t != 3 for t in q)-3*abs(v)+3*cost(e, r-e)-e*(r-e)
                    assert b*(n-b)+excess <= 3*((n*n//4+4)//3)
                    checked += 1
    for n in range(22, 117):
        for m in range(3, n//9+1):
            r = n-9*m
            if r != 4 and r < 7:
                continue
            fixed = n-3*m
            for b in range(3*(m-1)):
                for a in range(n):
                    v = min((a-b) % n, (b-a) % n)
                    if not v:
                        continue
                    pairs = min(same_sign_pairs(v, j, v)+same_sign_pairs(n-v, fixed-j, v)
                                for j in range(max(0, fixed+v-n), min(v, fixed)+1))
                    bound = (a*(n-a)-(fixed+1)//2-pairs+ordered_band_bound(a)
                             +ordered_band_bound(n-1-a))//3
                    assert bound <= (n*n//4+4)//3
    return checked


def physical_word(bank, charges, g, shapes, twists, gaps, b):
    m, padding = len(g), sum(gaps)
    n = 9*m+padding
    starts, cursor = [], 0
    for gap in gaps:
        starts.append(cursor)
        cursor += 9+gap
    p = sum(i < j for i, j in enumerate(g))
    e, q = quotas(m, p, b, padding)
    orders, local_charge = {}, 0
    for row in cycles(g):
        assert len(row) >= 3
        charge, sequence = cycle_plan(charges, row, shapes, q, twists)
        orders.update(zip(row, sequence))
        local_charge += charge
    sigma = list(range(n))
    for i, dest in enumerate(g):
        for k, at in enumerate(SHAPES[shapes[i]]):
            sigma[starts[i]+at] = starts[dest]+SHAPES[shapes[dest]][ORDERS[twists[i]][k]]
    panels, prefix, lower, skeleton = [[], []], [[], []], set(), []
    for i, start in enumerate(starts):
        pred = g.index(i)
        front, back, selected = bank.witness[shapes[i], q[i], orders[i], TWIST[twists[pred], orders[pred]]]
        selected = set(selected)
        if i < g[i]:
            selected.update(SHAPES[shapes[i]])
        lower.update(sigma[start+k] for k in selected)
        for side, groups in enumerate((front, back)):
            prefix[side].extend(shifted(bank.line.prepare(flat(groups)), start, n))
            for group in groups:
                data = tuple(start+k if side else sigma[start+k] for k in group)
                panels[side].extend(data[j:j+3] for j in range(0, len(data), 3))
        fixed = [(start+9+j,) for j in range(gaps[i])]
        skeleton.extend(fixed)
        for panel in panels:
            panel.extend(fixed)
    lower.update(x[0] for x in skeleton[:e])
    lo = [x for x in panels[1] if x[0] in lower]
    hi = [x for x in panels[0] if x[0] not in lower]
    assert sum(map(len, lo)) == b
    front = reorder_triples(list(panels[0]), lo+hi)
    back, correction = exchange_through_triples(panels[1], hi+lo, skeleton[:e], skeleton[e:])
    tile = tuple(sigma), b, prefix[0]+front, undo(prefix[1]+back)
    check(tile)
    length = len(tile[2])+len(tile[3])
    defect = sum(abs(i-j) for i, j in enumerate(g))-inversions(g)
    assert 3*length-b*(n-b) == local_charge-9*defect+correction
    assert correction <= 3*cost(e, padding-e)-e*(padding-e)
    assert length <= (n*n//4+4)//3
    return length


def main():
    cases = scalar_check()
    rng = Random(211301)
    bank = ExchangePrices()
    charges = 3*bank.prices.astype(int)-18-np.array([e*(6-e) for e in range(7)])[None, :, None, None]
    words = turns = split = 0
    for it in range(48):
        m = rng.randrange(3, 12)
        row = list(range(m))
        rng.shuffle(row)
        rows = [row]
        if m >= 6 and it % 2:
            cut = rng.randrange(3, m-2)
            rows = [row[:cut], row[cut:]]
        g = list(range(m))
        for row in rows:
            for i, j in zip(row, row[1:]+row[:1]):
                g[i] = j
        r = rng.choice([4, 7, 8, 9, 10, 11, 14, 20, 21, 26, 31])
        gaps = [0]*m
        for _ in range(r):
            gaps[rng.randrange(m)] += 1
        shapes = [rng.randrange(84) for _ in g]
        twists = [rng.randrange(6) for _ in g]
        n = 9*m+r
        p = sum(i < j for i, j in enumerate(g))
        for b in sorted({3*p, 3*p+1, n-3*(m-p), n//2, n//2-1, n//2+1}):
            turns += physical_word(bank, charges, g, shapes, twists, gaps, b)
            words += 1
            split += sum(t % 3 != 0 for t in gaps) >= 2
    assert split
    print(f'{cases} small quota cases, {words} full sorting words, {turns} turns, '
          f'{split} words with at least two nonaligned gaps')


if __name__ == '__main__':
    main()
