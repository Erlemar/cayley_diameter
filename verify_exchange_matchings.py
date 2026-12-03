"""Check the crossed and noncrossing matching extensions of the eighteen-site charts."""

from itertools import product
from math import ceil
from random import Random

from wrapped4_exchange_intervals import (
    HARD, ORDERS, SHAPES, TWIST, ExchangePrices, adjacent_pairs, check, common_cut,
    concatenate, flat, guarded_pairs, inverse_key, invert, local, matching_relative,
    move_to_front, quotas, shifted, undo,
)
from wrapped4_intervals import insert_many


def verify_cuts():
    count = 0
    for e in range(3, 10):
        for a, y in ExchangePrices.divisions(e):
            groups = []
            start = 0
            for width in (3, a, 6-a, 3, y, 6-y):
                groups.append(tuple(range(start, start+width)))
                start += width
            low = {groups[i] for i in (0, 1, 4)}
            for f, g, h, k in product(ORDERS, repeat=4):
                source = [groups[i] for i in f]+[groups[3+i] for i in h]
                rear = [groups[(3, 1, 2)[i]] for i in g]+[groups[(0, 4, 5)[i]] for i in k]
                source = [packet for packet in source if packet]
                rear = [packet for packet in rear if packet]
                p = move_to_front(source, [packet for packet in rear if packet in low])
                q = move_to_front(rear, [packet for packet in source if packet not in low])
                assert common_cut((range(18), e, p, undo(q)), 9)
                count += 1
    assert count == 23328
    print(count, 'packet order and quota combinations protect the middle cut')


def crossings(chords):
    return sum(l < a < h < z or a < l < z < h
               for i, (l, h) in enumerate(chords) for a, z in chords[i+1:])


def separated(bank, chords, keys, b):
    r = len(keys)
    n = 18*r
    if b > n//2:
        return invert(separated(bank, chords, [inverse_key(k) for k in keys], n-b))
    offsets = quotas(r, b)
    assert min(offsets) >= 3
    z = matching_relative(chords, keys)
    low, first, last = set(), [], []
    source = [None]*(2*r)
    rear = [None]*(2*r)
    charge = 0
    for (left, right), key, e in zip(chords, keys, offsets):
        i, j, pi, tau = key
        value, a, y, s, t = bank.plan(key, e)
        charge += 3*value-e*(18-e)
        low.update(9*right+v for v in SHAPES[j])
        for bin_id, entry in ((left, (i, a, s, TWIST[tau, t])),
                              (right, (j, y, t, TWIST[pi, s]))):
            origin = 9*bin_id
            f, g, blanks = bank.witness[entry]
            low.update(origin+v for v in blanks)
            source[bin_id] = [tuple(z[origin+v] for v in packet) for packet in f]
            rear[bin_id] = [tuple(origin+v for v in packet) for packet in g]
            first.extend(shifted(bank.line.prepare(flat(f)), origin, n))
            last.extend(shifted(bank.line.prepare(flat(g)), origin, n))
    source = [packet for group in source for packet in group]
    rear = [packet for group in rear for packet in group]
    first.extend(move_to_front(source, [p for p in rear if p[0] in low]))
    last.extend(move_to_front(rear, [p for p in source if p[0] not in low]))
    assert 3*(len(first)+len(last))-b*(n-b) == charge-18*crossings(chords)
    return z, b, first, undo(last)


def recut(chords, keys):
    """Put consecutive mates at the first two sites in the cyclic order of bins."""
    count = 2*len(chords)
    cut = next(l for l, h in chords if h == l+1)
    result = []
    for (l, h), key in zip(chords, keys):
        l, h = (l-cut) % count, (h-cut) % count
        if l > h:
            i, j, a, b = key
            key = j, i, b, a
            l, h = h, l
        result.append(((l, h), key))
    return list(zip(*sorted(result)))


def forest(bank, joint, paired, chords, keys, b):
    r = len(chords)
    n = 18*r
    if b > n//2:
        return invert(forest(bank, joint, paired, chords, [inverse_key(k) for k in keys], n-b))
    assert chords[0] == (0, 1) and not crossings(chords)
    sequence = [None]*(2*r)
    for i, (l, h) in enumerate(chords):
        sequence[l] = sequence[h] = i
    offsets = quotas(r, b)
    assert min(offsets) >= 3
    prefix = []
    if offsets[0] != 9:
        prefix.append(local(bank, joint, keys[0], offsets[0]))
        sequence = sequence[2:]
        offsets = offsets[1:]
    gaps = [[] for _ in range(len(sequence)+1)]
    def remove(pos, k, tile):
        inside = [(9*j, concatenate(gaps[pos+j])) for j in range(1, k) if gaps[pos+j]]
        tile = insert_many(tile, inside)
        gaps[pos:pos+k+1] = [gaps[pos]+[tile]+gaps[pos+k]]
        del sequence[pos:pos+k]
    for e in offsets:
        if e == 9:
            continue
        pos = next(j for j in range(len(sequence)-1) if sequence[j] == sequence[j+1])
        remove(pos, 2, local(bank, joint, keys[sequence[pos]], e))
    while sequence:
        found = False
        for j in range(len(sequence)-3):
            a, b1, c, d = sequence[j:j+4]
            nested = a == d and b1 == c
            if not nested and not (a == b1 and c == d):
                continue
            other = b1 if nested else c
            if keys[a] not in HARD or keys[other] not in HARD:
                continue
            remove(j, 4, paired[nested][keys[a][0], keys[other][0]])
            found = True
            break
        if found:
            continue
        leaves = [j for j in range(len(sequence)-1) if sequence[j] == sequence[j+1]]
        pos = min(leaves, key=lambda j: keys[sequence[j]] in HARD)
        remove(pos, 2, local(bank, joint, keys[sequence[pos]], 9))
    return concatenate(prefix+gaps[0])


def check_exterior():
    for a, target in ((8, 89), (10, 84), (11, 97)):
        h = (a+1)//2
        counts = {(0, 0): 0}
        for length in (a, 36-a):
            slots = [h]*(length//h)
            if length % h:
                slots.append(length % h)
            for width in slots+[0]:
                updated = {}
                for (used, previous), price in counts.items():
                    for k in range(min(width, 24-used)+1):
                        candidate = price+k*(k-1)//2+previous*k
                        idx = used+k, k
                        updated[idx] = min(updated.get(idx, 10000), candidate)
                counts = updated
        assert counts[24, 0]+12+(13-a)**2 == target
    assert all(ceil(288/ceil(36/a))+max(0, 13-a)**2 >= 84
               for a in range(1, 19) if a not in (8, 10, 11))


def noncrossing(indices, rng):
    if not indices:
        return []
    j = rng.randrange(1, len(indices), 2)
    return ([(indices[0], indices[j])] + noncrossing(indices[1:j], rng)
            + noncrossing(indices[j+1:], rng))


def verify():
    check_exterior()
    verify_cuts()
    bank = ExchangePrices()
    exceptions = bank.census()
    joint = adjacent_pairs(exceptions)
    paired = [guarded_pairs(), guarded_pairs(True)]
    rng = Random(183618)
    special = sorted(HARD)
    all_exceptions = sorted(joint)
    totals = [0, 0]
    cases = [0, 0]
    for seq in range(225):
        r = rng.randint(2, 10)
        vertices = list(range(2*r))
        b = rng.randint(3*r, 15*r)
        if seq % 3 == 0:
            rng.shuffle(vertices)
            chords = [tuple(sorted(v)) for v in zip(vertices[::2], vertices[1::2])]
            keys = [rng.choice(all_exceptions) for _ in chords]
            if len(keys) > 6*crossings(chords)+1:
                for j in range(1, len(keys)):
                    keys[j] = (1, 2, 0, 0)
            tile = separated(bank, chords, keys, b)
            kind = 0
        else:
            chords = noncrossing(vertices, rng)
            if seq % 3 == 1:
                keys = [rng.choice(special) for _ in chords]
            else:
                keys = [rng.choice(all_exceptions) for _ in chords]
                keys = [(0, 0, 0, 0) if key in HARD else key for key in keys]
                keys[rng.randrange(r)] = rng.choice(special)
            chords, keys = recut(chords, keys)
            tile = forest(bank, joint, paired, chords, keys, b)
            kind = 1
        assert tile[0] == matching_relative(chords, keys) and tile[1] == b
        check(tile)
        length = len(tile[2])+len(tile[3])
        assert length <= (81*r*r+4)//3
        cases[kind] += 1
        totals[kind] += length
    print('Crossed and forest cases:', cases, 'physical turns:', totals)


if __name__ == '__main__':
    verify()
