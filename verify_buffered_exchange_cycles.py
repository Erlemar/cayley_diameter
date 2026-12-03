"""Replay the mixed-cycle construction with irregular nine-site bins and a stationary interval."""

from random import Random

from verify_exchange_matchings import noncrossing
from verify_mobile_triples import finish_panels
from wrapped4_all_exchange_matchings import center_sequence, centered_core, crosses
from wrapped4_exchange_intervals import HARD, ORDERS, SHAPES, TWIST, adjacent_pairs, check, guarded_pairs, shifted
from wrapped4_intervals import join_two
from wrapped4_irregular_marked_triples import LocalPrices, allocations, pair_profiles, price_cycle
from wrapped4_scattered_three_blocks import cycles, stationary_word
from wrapped4_antipodal_thirds import inversions


def example(bank, joint, pairs, g, shapes, internal, spacers, width, b):
    m = len(g)
    size = 9*m+3*sum(spacers)
    p = sum(i < j for i, j in enumerate(g))
    e, stationary, quotas = allocations(m, 3*sum(spacers), width, p, b)
    rows = list(cycles(g))
    chords = [tuple(sorted(row)) for row in rows if len(row) == 2]
    keys = [(shapes[i], shapes[j], internal[i], internal[j]) for i, j in chords]
    pending = {k for k, ((i,j), key) in enumerate(zip(chords, keys))
               if key in joint and quotas[i] == quotas[j] == 3}
    for i in range(len(chords)):
        if i not in pending:
            continue
        j = next((j for j in sorted(pending) if crosses(chords[i], chords[j])), None)
        if j is not None:
            pending.difference_update((i,j))
    if not pending:
        return None
    core_ids = {j for k in pending for j in chords[k]}
    tile, ranks = centered_core(None, joint, pairs, keys, center_sequence(chords, pending))
    core_b = tile[1]
    orders = {}
    charge = 0
    for row in rows:
        if row[0] in core_ids:
            continue
        candidates = [quotas]
        if len(row) == 2:
            i,j = row
            total = quotas[i]+quotas[j]
            candidates = []
            for x in (0,3,6):
                if 0 <= total-x <= 6:
                    trial = quotas.copy()
                    trial[i], trial[j] = x,total-x
                    candidates.append(trial)
        (price, states), quotas = min((price_cycle(bank.values, shapes, row, q, internal), q)
                                     for q in candidates)
        orders.update(zip(row, states))
        charge += price
    pos = []
    n = 0
    for count in spacers:
        pos.append(n)
        n += 9+3*count
    assert n == size
    relative = list(range(n))
    for i, j in enumerate(g):
        for k, site in enumerate(SHAPES[shapes[i]]):
            relative[pos[i]+site] = pos[j]+SHAPES[shapes[j]][ORDERS[internal[i]][k]]
    lower_labels = set()
    lower_packets = [set(),set()]
    panels, prefix, home = [[],[]], [[],[]], [{},{}]
    bin_words = {}
    for i, j in enumerate(g):
        if i in core_ids:
            continue
        prev = g.index(i)
        key = shapes[i], quotas[i], orders[i], TWIST[internal[prev], orders[prev]]
        f, q, low = bank.witness[key]
        low = set(low)
        if i < j:
            low.update(SHAPES[shapes[i]])
        lower_labels.update(relative[pos[i]+v] for v in low)
        bin_words[i] = f,q
    cut = 0
    def add(side, packet):
        lower = packet[0] in lower_labels
        assert all((v in lower_labels) == lower for v in packet)
        if lower:
            lower_packets[side].add(packet)
        ell = ranks[cut]
        if side:
            home[side][packet] = len(tile[0])-core_b+ell if lower else cut-ell
        else:
            home[side][packet] = ell if lower else core_b+cut-ell
        panels[side].append(packet)
    for i in range(m):
        start = pos[i]
        if i in core_ids:
            for side in range(2):
                panels[side].extend(((start+j if side else relative[start+j]),) for j in range(9))
            cut += 9
        else:
            for side, order in enumerate(bin_words[i]):
                prefix[side].extend(shifted(bank.line.prepare(order), start, n))
                labels = tuple((start+j if side else relative[start+j]) for j in order)
                for k in (0,3,6):
                    add(side, labels[k:k+3])
        for off in range(spacers[i]):
            packet = tuple(range(start+9+3*off, start+12+3*off))
            if stationary:
                lower_labels.update(packet)
                stationary -= 3
            for side in range(2):
                add(side, packet)
    assert stationary == 0 and lower_packets[0] == lower_packets[1]
    part = finish_panels(relative, tile, panels, home, lower_packets[0], prefix, b-e)
    ext = [i for i in range(m) if i not in core_ids]
    coarse = [ext.index(g[i]) for i in ext]
    q = sum(abs(i-j) for i,j in enumerate(coarse))-inversions(coarse)
    core_charge = 3*(len(tile[2])+len(tile[3]))-core_b*(len(tile[0])-core_b)
    assert 3*(len(part[2])+len(part[3]))-(b-e)*(n-b+e) == core_charge+charge-9*q
    result = join_two(part, (tuple(range(width)), e, stationary_word(width, e), ()))
    check(result)
    assert result[0] == tuple(relative)+tuple(range(n, n+width)) and result[1] == b
    length = len(result[2])+len(result[3])
    assert length <= ((n+width)**2//4+4)//3
    return length


def verify():
    bank = LocalPrices()
    joint = adjacent_pairs(pair_profiles(bank.values))
    pairs = [guarded_pairs(),guarded_pairs(True)]
    rng = Random(210903)
    chosen, turns = 0,0
    for step in range(45):
        r = rng.randrange(1,6)
        l = rng.randrange(3,8)
        m = 2*r+l
        sites = sorted(rng.sample(range(m), 2*r))
        beads = sorted(set(range(m))-set(sites))
        rng.shuffle(beads)
        g = list(range(m))
        for i,j in zip(beads,beads[1:]+beads[:1]):
            g[i] = j
        shapes = [rng.randrange(84) for _ in range(m)]
        internal = [rng.randrange(6) for _ in range(m)]
        for i,j in noncrossing(sites,rng):
            g[i],g[j] = j,i
            shapes[i],shapes[j],internal[i],internal[j] = rng.choice(sorted(HARD if step%2 else joint))
        spacers = [rng.randrange(2) if step%3 else 0 for _ in range(m)]
        w = 21+step%9
        n = 9*m+3*sum(spacers)+w
        for b in (n//2, n//2-1, n//2+2, n//2+7):
            length = example(bank,joint,pairs,g,shapes,internal,spacers,w,b)
            if length is not None:
                turns += length
                chosen += 1
    print(f'{chosen} buffered mixed-cycle words used an exceptional core, {turns} verified turns')


if __name__ == '__main__':
    verify()
