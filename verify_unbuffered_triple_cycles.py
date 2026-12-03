"""Verify the split-quota prices and replay arbitrary coarse cycles without a stationary buffer."""
from itertools import product
from random import Random

import numpy as np

from verify_exchange_matchings import noncrossing
from verify_mobile_triples import finish_panels
from wrapped4_all_exchange_matchings import center_sequence, centered_core, crosses
from wrapped4_antipodal_thirds import inversions
from wrapped4_exchange_intervals import (
    HARD, ORDERS, SHAPES, TWIST, ExchangePrices, adjacent_pairs, flat, guarded_pairs, shifted,
)
from wrapped4_irregular_marked_triples import representatives
from wrapped4_scattered_three_blocks import cycles


def verify_prices(charges):
    aligned = charges[:, ::3] // 3 - np.array([3, 1, 3])[None, :, None, None]
    regular = representatives(aligned)
    assert len(regular) == 25
    partial = {}
    expected = {
        1: [10, 13, 13, 16, 16, 19, 19, 22, 25, 25],
        2: [10, 10, 13, 13, 16, 16, 19, 22, 22, 25],
    }
    for e in (1, 2, 4, 5):
        partial[e] = representatives((charges[:, e]+18+e*(6-e))//3)
    current = regular
    for length in range(2, 12):
        for e, bank in partial.items():
            matrices = np.stack([(x[:, :, None]+y[t][None, :, :]).min(axis=1)
                                 for x, y, t in product(current, bank, TWIST)])
            # The ordinary entries here have already paid their normalizing subtractions.
            value = 3*int(matrices[:, np.arange(6), TWIST].min(axis=-1).max())-18-e*(6-e)
            assert value == expected[min(e, 6-e)][length-2]
            if length >= 3:
                assert value <= 3*length+(e-3)**2
        if length < 11:
            current = representatives(np.stack([(x[:, :, None]+y[t][None, :, :]).min(axis=1)
                                               for x, y, t in product(current, regular, TWIST)]))


def cycle_plan(charges, row, shapes, quotas, twists, wide=None):
    best = None
    for start in range(6):
        states = {start: (0, ())}
        for j, i in enumerate(row):
            previous = row[j-1]
            prices = wide.charges if wide is not None and i == 0 else charges
            matrix = prices[shapes[i], quotas[i]]
            choices = [start] if j == len(row)-1 else range(6)
            states = {s: min((value+int(matrix[s, TWIST[twists[previous], t]]), path+(s,))
                             for t, (value, path) in states.items()) for s in choices}
        if best is None or states[start] < best:
            best = states[start]
    return best


def build(bank, charges, joint, paired, g, shapes, twists, b, spacers, spacer_width=9, wide=None):
    m = len(g)
    widths = [9]*m
    if wide is not None:
        widths[0] = wide.width
    pos = []
    n = 0
    for width, gap in zip(widths, spacers):
        pos.append(n)
        n += width+spacer_width*gap
    p = sum(i < j for i, j in enumerate(g))
    triples_per_spacer = spacer_width//3
    rows = list(cycles(g))
    available = range(triples_per_spacer*sum(spacers)+1)
    quotas = [3]*m
    if wide is None:
        stationary = min(available, key=lambda j: abs(b-3*(p+m+j)))
        delta = b-3*(p+m+stationary)
        k, u = divmod(abs(delta), 3)
        assert abs(delta) <= 3*m and g[g[0]] != 0
        quotas[0] += u if delta >= 0 else -u
        regular_start = int(bool(u))
    else:
        length = next(len(row) for row in rows if 0 in row)
        options = []
        for e in range(b % 3, wide.width-2, 3):
            j = min(available, key=lambda j: abs(b-e-3*(p+m-1+j)))
            d = b-e-3*(p+m-1+j)
            if abs(d) <= 3*(m-1):
                options.append((2*abs(d)+wide.extra(length, e), e, j, d))
        _, quotas[0], stationary, delta = min(options)
        k, regular_start = abs(delta)//3, 1
    for i in range(regular_start, regular_start+k):
        quotas[i] += 3 if delta >= 0 else -3
    assert b == 3*(p+stationary)+sum(quotas)
    chords = [tuple(sorted(row)) for row in rows if len(row) == 2]
    keys = [(shapes[i], shapes[j], twists[i], twists[j]) for i, j in chords]
    core = {i for i, ((l, h), key) in enumerate(zip(chords, keys))
            if key in joint and quotas[l] == quotas[h] == 3 and (wide is None or l != 0)}
    for i in range(len(chords)):
        if i in core:
            j = next((j for j in sorted(core) if crosses(chords[i], chords[j])), None)
            if j is not None:
                core.difference_update((i, j))
    base = centered_core(bank, joint, paired, keys, center_sequence(chords, core))
    tile, ranks = base if base is not None else (((), 0, (), ()), {0: 0})
    core_ids = {i for k in core for i in chords[k]}
    plans = {}
    charge = 0
    for row in rows:
        if row[0] in core_ids:
            continue
        candidates = [quotas]
        if len(row) == 2 and (wide is None or 0 not in row):
            i, j = row
            total = quotas[i]+quotas[j]
            candidates = []
            for a in (0, 3, 6):
                if 0 <= total-a <= 6:
                    q = quotas.copy()
                    q[i], q[j] = a, total-a
                    candidates.append(q)
        (value, orders), quotas = min((cycle_plan(charges, row, shapes, q, twists, wide), q) for q in candidates)
        plans.update(zip(row, orders))
        charge += value
    relative = list(range(n))
    positions = [wide.shapes[s] if wide is not None and i == 0 else SHAPES[s]
                 for i, s in enumerate(shapes)]
    for i, j in enumerate(g):
        for k, slot in enumerate(positions[i]):
            relative[pos[i]+slot] = pos[j]+positions[j][ORDERS[twists[i]][k]]
    lower_labels = set()
    layouts = {}
    for i, s in plans.items():
        previous = g.index(i)
        source = wide if wide is not None and i == 0 else bank
        first, rear, low = source.witness[shapes[i], quotas[i], s, TWIST[twists[previous], plans[previous]]]
        layouts[i] = first, rear
        members = set(low)
        if i < g[i]:
            members.update(positions[i])
        lower_labels.update(relative[pos[i]+j] for j in members)
    panels, home, prefix = [[], []], [{}, {}], [[], []]
    lower, irregular = set(), set()
    cut = 0
    def add(item, side, is_lower):
        if is_lower:
            lower.add(item)
        ell = ranks[cut]
        base_b = tile[1]
        if side:
            home[1][item] = len(tile[0])-base_b+ell if is_lower else cut-ell
        else:
            home[0][item] = ell if is_lower else base_b+cut-ell
        panels[side].append(item)

    for i, start in enumerate(pos):
        if i in core_ids:
            for side in range(2):
                panels[side].extend(((start+j if side else relative[start+j]),) for j in range(9))
            cut += 9
        else:
            line = wide if wide is not None and i == 0 else bank.line
            for side, groups in enumerate(layouts[i]):
                prefix[side].extend(shifted(line.prepare(flat(groups)), start, n))
                for packet in groups:
                    data = tuple(start+j if side else relative[start+j] for j in packet)
                    step = 3 if len(data) % 3 == 0 else len(data)
                    for off in range(0, len(data), step):
                        item = data[off:off+step]
                        is_lower = item[0] in lower_labels
                        assert all((j in lower_labels) == is_lower for j in item)
                        if len(item) != 3:
                            assert i == 0 and cut == 0
                            irregular.add(item)
                        add(item, side, is_lower)
        for j in range(triples_per_spacer*spacers[i]):
            at = start+widths[i]+3*j
            item = tuple(range(at, at+3))
            for side in range(2):
                add(item, side, stationary > 0)
            stationary = max(0, stationary-1)
    assert stationary == 0
    result = finish_panels(relative, tile, panels, home, lower, prefix, b, irregular)
    outside = sorted(plans)
    coarse = [outside.index(g[i]) for i in outside]
    deficit = sum(abs(i-j) for i, j in enumerate(coarse))-inversions(coarse)
    turns = len(result[2])+len(result[3])
    base_charge = 3*(len(tile[2])+len(tile[3]))-tile[1]*(len(tile[0])-tile[1])
    assert 3*turns-b*(n-b) == base_charge+charge-9*deficit
    assert turns <= (n*n//4+4)//3
    return turns, bool(base)


def main():
    bank = ExchangePrices()
    charges = 3*bank.prices.astype(int)-18-np.array([e*(6-e) for e in range(7)])[None, :, None, None]
    verify_prices(charges)
    joint = adjacent_pairs(bank.census())
    paired = [guarded_pairs(), guarded_pairs(True)]
    rng = Random(77123)
    count = turns = with_base = with_two_long = 0
    for j in range(48):
        m = rng.randrange(3, 14)
        long_size = rng.choice([v for v in range(3, m+1) if (m-v) % 2 == 0])
        long = [0]+rng.sample(range(1, m), long_size-1)
        g = list(range(m))
        long_cycles = [long]
        if j % 3 == 0 and long_size >= 6:
            split = rng.randrange(3, long_size-2)
            long_cycles = [long[:split], long[split:]]
        for row in long_cycles:
            for a, v in zip(row, row[1:]+row[:1]):
                g[a] = v
        shapes = [rng.randrange(84) for _ in range(m)]
        twists = [rng.randrange(6) for _ in range(m)]
        other = sorted(set(range(m))-set(long))
        for a, v in noncrossing(other, rng):
            g[a], g[v] = v, a
            shapes[a], shapes[v], twists[a], twists[v] = rng.choice(sorted(HARD if j % 2 else joint))
        p = sum(i < v for i, v in enumerate(g))
        for spacer_width, spacers in [(9, [0]*m), (9, [rng.randrange(2) for _ in range(m)]),
                                      (3, [rng.randrange(3) for _ in range(m)])]:
            padding = spacer_width*sum(spacers)
            end = 3*p+6*m+padding
            mid = (9*m+padding)//2
            for b in sorted({3*p, 3*p+1, end-1, end, mid, mid-1, mid+1}):
                length, base = build(bank, charges, joint, paired, g, shapes, twists, b, spacers,
                                     spacer_width)
                count += 1
                turns += length
                with_base += base
                with_two_long += len(long_cycles) == 2
    assert with_base and with_two_long
    print(f'{count} ordinary words, {turns} turns, {with_base} using a nonempty exceptional base, '
          f'{with_two_long} using two longer cycles')


if __name__ == '__main__':
    main()
