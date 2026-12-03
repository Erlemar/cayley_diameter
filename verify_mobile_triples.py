"""Carry labeled triples between different cuts of a paired 36-site certificate."""

from random import Random

from wrapped4_exchange_intervals import (
    HARD, ORDERS, SHAPES, TWIST, ExchangePrices, flat, guarded_pairs,
    rectangle, shifted, undo,
)
from wrapped4_growth import step
from wrapped4_intervals import check


def compatible_ranks(tile, cuts=None):
    """Choose complementary, nondecreasing lower and upper ranks at every bin boundary."""
    z, b, front, back = tile
    n = len(z)
    cuts = list(range(0, n+1, 9)) if cuts is None else list(cuts)
    assert cuts[0] == 0 and cuts[-1] == n
    options = []
    for d in cuts:
        def limits(word):
            left = right = d
            for move in word:
                left = step(n, left, -1, move)
                right = step(n, right, 1, move)
            return left, right
        x, y = limits(front)
        u, v = limits(undo(back))
        lower = max(0, d-(n-b), v-(n-b), d-u)
        upper = min(b, d, x, b+d-y)
        options.append(range(lower, upper+1))
    viable = set(options[-1])
    allowed = [viable]
    steps = [y-x for x, y in zip(cuts, cuts[1:])]
    for choices, width in zip(reversed(options[:-1]), reversed(steps)):
        viable = {x for x in choices if any(x <= y <= x+width for y in viable)}
        allowed.append(viable)
    if not viable:
        raise StopIteration("There are no complementary ranks at these cuts.")
    seq = [min(viable)]
    for choices, width in zip(reversed(allowed[:-1]), steps):
        seq.append(min(y for y in choices if seq[-1] <= y <= seq[-1]+width))
    return dict(zip(cuts, seq))


def reorder(current, desired, boundary_packets=()):
    """Sort whole packets along the line. A pair of base singles never exchanges here."""
    if current == desired:
        return []
    result = []
    start = 0
    for i, item in enumerate(desired):
        j = current.index(item, i)
        pos = start+sum(len(x) for x in current[i:j])
        for k in range(j, i, -1):
            other = current[k-1]
            pos -= len(other)
            assert (len(other) == 3 or len(item) == 3
                    or (item in boundary_packets and other in boundary_packets))
            result.extend(rectangle(len(other), len(item), pos))
            current[k-1], current[k] = item, other
        start += len(item)
    assert current == desired
    return result


def cross_boundary_band(current, desired, packet, base, width):
    """Move a short boundary packet across its full three-divisible base band."""
    if not width:
        return []
    assert width % 3 == 0
    begin = current.index(packet)+1
    end = current.index(base[width-1])+1
    band = current[begin:end]
    fixed = set(base[:width])
    assert [x for x in band if x in fixed] == base[:width]
    before_packet = set(desired[:desired.index(packet)])
    keep = [x for x in band if x in before_packet]
    evacuate = [x for x in band if x not in before_packet]
    assert all(len(x) == 3 for x in evacuate)
    arranged = current[:begin]+keep+evacuate+current[end:]
    moves = reorder(current, arranged)
    length = sum(map(len, keep))
    assert length % 3 == 0
    offset = sum(map(len, current[:begin-1]))
    moves.extend(rectangle(len(packet), length, offset))
    current[begin-1:begin+len(keep)] = keep+[packet]
    return moves


def through_panel(start, word, left_movers, ends, boundary_packets=()):
    """At an interior cut, clear one direction and take the other triples across the pivot."""
    base = [x for x in start if x not in ends]
    n = len(base)
    assert all(len(x) == 1 for x in base)
    packets = [x for x in start if x in ends]
    dirs = [-1 if p in left_movers else 1 for p in packets]
    cuts = [sum(x not in ends for x in start[:start.index(p)]) for p in packets]
    for p, d in zip(packets, cuts):
        assert len(p) == 3 or (p in boundary_packets and d == 0)
    def desired(c):
        slots = [[] for _ in range(n+1)]
        for j in sorted(range(len(c)), key=lambda t: (c[t], dirs[t], t)):
            slots[c[j]].append(packets[j])
        return [entry for i in range(n+1) for entry in slots[i]+base[i:i+1]]
    current = list(start)
    moves = reorder(current, desired(cuts), boundary_packets)
    for m in word:
        a = abs(m)-1
        next_cuts = [step(n, d, s, m) for d, s in zip(cuts, dirs)]
        outside = [y if s*m > 0 else x for x, y, s in zip(cuts, next_cuts, dirs)]
        moves.extend(reorder(current, desired(outside)))
        first = current.index(base[a])
        last = current.index(base[a+3])
        span = sum(map(len, current[first:last+1]))
        at = sum(map(len, current[:first]))
        assert (span-1) % 3 == 0
        if m > 0:
            moves.extend(rectangle(1, span-1, at))
            current.insert(last, current.pop(first))
            base.insert(a+3, base.pop(a))
        else:
            moves.extend(rectangle(span-1, 1, at))
            current.insert(first, current.pop(last))
            base.insert(a, base.pop(a+3))
        cuts = next_cuts
        moves.extend(reorder(current, desired(cuts)))
    goals = [ends[p] for p in packets]
    assert all(s*(y-x) >= 0 for s, x, y in zip(dirs, cuts, goals))
    final_order = desired(goals)
    for packet in boundary_packets:
        if packet not in left_movers:
            moves.extend(cross_boundary_band(current, final_order, packet, base, ends[packet]))
    moves.extend(reorder(current, final_order, boundary_packets))
    return current, moves


def substitute(tile, ranks, d, child, child_ranks):
    """Insert a chart using its parent's specified ranks on both panels."""
    z, b, p, q = tile
    inner, k, f, g = child
    n, h = len(z), len(inner)
    assert h % 3 == k % 3 == 0
    def base_image(x):
        return x+h if x >= d else x
    result = tuple(base_image(x) for x in z[:d])+tuple(d+x for x in inner)+tuple(base_image(x) for x in z[d:])
    prepared = list(inner)
    ordinary = list(range(h))
    from verify_triple_tiles import turn
    for m in f:
        turn(prepared, m)
    for m in undo(g):
        turn(ordinary, m)
    assert prepared == ordinary[h-k:]+ordinary[:h-k]
    bands = [tuple(d+x for x in prepared[j:j+3]) for j in range(0, h, 3)]
    lo, hi = bands[:k//3], bands[k//3:]
    all_moves = []
    for back in (False, True):
        base = [(base_image(j),) for j in (range(n) if back else z)]
        inserted = hi+lo if back else lo+hi
        start = base[:d]+inserted+base[d:]
        ell = ranks[d]
        u = d-ell
        goals = {v: (n-b+ell if back else ell) for v in lo}
        goals.update({v: (u if back else b+u) for v in hi})
        _, steps = through_panel(start, undo(q) if back else p, set(hi if back else lo), goals)
        all_moves.append(list(shifted(undo(g) if back else f, d, n+h))+steps)
    answer = result, b+k, all_moves[0], undo(all_moves[1])
    assert (3*(len(answer[2])+len(answer[3]))-(b+k)*(n+h-b-k)
            == 3*(len(p)+len(q)+len(f)+len(g))-b*(n-b)-k*(h-k))
    extended = {old+(h if old > d else 0): rank+(k if old > d else 0)
                for old, rank in ranks.items()}
    extended.update({d+inner_cut: ranks[d]+rank for inner_cut, rank in child_ranks.items()})
    return answer, extended


def check_ranks(tile, ranks):
    z, b, p, q = tile
    n = len(z)
    last_d = last_l = 0
    for d, l in sorted(ranks.items()):
        assert 0 <= l-last_l <= d-last_d
        last_d, last_l = d, l
        for word, low, high in ((p, l, b+d-l), (undo(q), d-l, n-b+l)):
            x = y = d
            for m in word:
                x = step(n, x, -1, m)
                y = step(n, y, 1, m)
            assert low <= x and high >= y, (n, d, l, x, y, low, high)


def merge_exchanges(bank, tile, core_bins, outer_pairs, outer_keys, offsets, n):
    z0, b, p, q = tile
    if not outer_pairs:
        assert core_bins == list(range(n//9)) and len(z0) == n
        return tile
    ranks = compatible_ranks(tile)
    old = [9*i+j for i in core_bins for j in range(9)]
    z = list(range(n))
    for i, v in enumerate(z0):
        z[old[i]] = old[v]
    winds = [set(), set()]
    regions = [[None]*(n//9) for _ in range(2)]
    home = [{}, {}]
    prefix = [[], []]
    aligned = charge = 0
    for (l, h), key, e in zip(outer_pairs, outer_keys, offsets):
        i, j, pi, tau = key
        for k in range(3):
            z[9*l+SHAPES[i][k]] = 9*h+SHAPES[j][ORDERS[pi][k]]
            z[9*h+SHAPES[j][k]] = 9*l+SHAPES[i][ORDERS[tau][k]]
        assert e in (3, 6, 9)
        price, a, y, s, t = bank.plan(key, e)
        aligned += e
        charge += 3*price-e*(18-e)
        low = {9*h+v for v in SHAPES[j]}
        for cell, entry in ((l, (i, a, s, TWIST[tau, t])), (h, (j, y, t, TWIST[pi, s]))):
            low.update(9*cell+v for v in bank.witness[entry][2])
        for cell, entry in ((l, (i, a, s, TWIST[tau, t])), (h, (j, y, t, TWIST[pi, s]))):
            front, rear, _ = bank.witness[entry]
            cuts = 9*sum(k < cell for k in core_bins)
            for side, layout in enumerate((front, rear)):
                prefix[side].extend(shifted(bank.line.prepare(flat(layout)), 9*cell, n))
                packets = []
                for group in layout:
                    values = tuple((9*cell+v if side else z[9*cell+v]) for v in group)
                    assert len(values) in (3, 6)
                    for k in range(0, len(values), 3):
                        packet = values[k:k+3]
                        lower = packet[0] in low
                        assert all((v in low) == lower for v in packet)
                        packets.append(packet)
                        if lower:
                            winds[side].add(packet)
                        if side:
                            home[side][packet] = len(z0)-b+ranks[cuts] if lower else cuts-ranks[cuts]
                        else:
                            home[side][packet] = ranks[cuts] if lower else b+cuts-ranks[cuts]
                regions[side][cell] = packets
    assert winds[0] == winds[1]
    for j in core_bins:
        for side in range(2):
            regions[side][j] = [((9*j+k if side else z[9*j+k]),) for k in range(9)]
    panels = [[p for block in side for p in block] for side in regions]
    offset = aligned+b
    result = finish_panels(z, tile, panels, home, winds[0], prefix, offset)
    u = sum(l < x < h < y or x < l < y < h for i, (l, h) in enumerate(outer_pairs)
            for x, y in outer_pairs[i+1:])
    core_charge = 3*(len(p)+len(q))-b*(len(z0)-b)
    assert 3*(len(result[2])+len(result[3]))-offset*(n-offset) == core_charge+charge-18*u
    return result


def finish_panels(z, tile, panels, home, lower, prefix, offset, boundary_packets=()):
    front, f = through_panel(panels[0], tile[2], lower, home[0], boundary_packets)
    back, g = through_panel(panels[1], undo(tile[3]), set(home[1])-lower, home[1], boundary_packets)
    def split(items, width):
        done = 0
        for j, x in enumerate(items):
            if done == width:
                return items[:j], items[j:]
            done += len(x)
        assert done == width
        return items, []
    lf, uf = split(front, offset)
    ub, lb = split(back, len(z)-offset)
    f.extend(reorder(front, lb+uf))
    g.extend(reorder(back, uf+lb))
    result = tuple(z), offset, prefix[0]+f, undo(prefix[1]+g)
    check(result)
    return result


def verify():
    totals = cases = 0
    bank = ExchangePrices()
    rng = Random(36844)
    for nested in (False, True):
        for types, tile in guarded_pairs(nested).items():
            ranks = compatible_ranks(tile)
            print('nested' if nested else 'disjoint', types, list(ranks.values()))
            for rep in range(12):
                r = 1+rep % 7
                count = 2*r+4
                core_bins = sorted(rng.sample(range(count), 4))
                others = [j for j in range(count) if j not in core_bins]
                rng.shuffle(others)
                outer_pairs = [tuple(sorted(pair)) for pair in zip(others[::2], others[1::2])]
                keys = [rng.choice(sorted(HARD)) if rng.randrange(3) == 0 else
                        (rng.randrange(84), rng.randrange(84), rng.randrange(6), rng.randrange(6))
                        for _ in outer_pairs]
                result = merge_exchanges(bank, tile, core_bins, outer_pairs, keys, [9]*r, 9*count)
                totals += len(result[2])+len(result[3])
                cases += 1
    print(f'{cases} interleaved layouts replayed, {totals} physical turns')


if __name__ == '__main__':
    verify()
