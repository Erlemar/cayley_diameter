"""Certify all rotations of strings of independent exchanges on eighteen sites."""

from itertools import combinations_with_replacement
from pathlib import Path
from random import Random

import numpy as np

from wrapped4_general import shifted, undo
from wrapped4_intervals import check, common_cut, concatenate, insert
from wrapped4_irregular_marked_triples import (
    BLANK_ORDERS, NineSiteBank, ORDERS, SHAPES, TWIST, adjacent_pairs,
)
from wrapped4_runs import rectangle


HARD = {(6, 27, 5, 5), (27, 6, 5, 5)}
INVERSE = tuple(ORDERS.index(tuple(p.index(j) for j in range(3))) for p in ORDERS)


def cost(a, b):
    return len(rectangle(a, b, 0)) if a and b else 0


def relative(key):
    i, j, a, b = key
    z = list(range(18))
    for k in range(3):
        z[SHAPES[i][k]] = 9 + SHAPES[j][ORDERS[a][k]]
        z[9 + SHAPES[j][k]] = SHAPES[i][ORDERS[b][k]]
    return tuple(z)


def inverse_key(key):
    i, j, a, b = key
    return i, j, INVERSE[b], INVERSE[a]


def invert(tile):
    z, e, p, q = tile
    return tuple(z.index(i) for i in range(len(z))), len(z)-e, undo(q), undo(p)


def flat(groups):
    return tuple(v for packet in groups for v in packet)


def move_to_front(packets, wanted):
    """Keep both orders and exchange one pair of named packets at a time."""
    current = list(packets)
    result = []
    for fixed, packet in enumerate(wanted):
        j = current.index(packet)
        start = sum(map(len, current[:j]))
        while j > fixed:
            previous = current[j-1]
            start -= len(previous)
            result.extend(rectangle(len(previous), len(packet), start))
            current[j-1], current[j] = packet, previous
            j -= 1
    return result


class ExchangePrices:
    def __init__(self):
        self.line = NineSiteBank()
        self.prices = np.empty((84, 7, 6, 6), dtype=np.int16)
        self.witness = {}
        for i, shape in enumerate(SHAPES):
            blanks = tuple(sorted(set(range(9))-set(shape)))
            rows = [tuple(blanks[t] for t in perm) for perm in BLANK_ORDERS]
            marks = [tuple(shape[t] for t in perm) for perm in ORDERS]
            for a in range(7):
                front = np.full((720, 6), 100, dtype=np.int16)
                back = front.copy()
                first_slot = np.zeros_like(front)
                last_slot = np.zeros_like(back)
                h = 6-a
                def layout(row, s, slot):
                    groups = (marks[s], rows[row][:a], rows[row][a:])
                    return tuple(groups[k] for k in ORDERS[slot] if groups[k])
                for slot, order in enumerate(ORDERS):
                    m, l, u = map(order.index, range(3))
                    first = a*(m < l) + h*(u < m) + cost(a, h)*(u < l)
                    last = a*(l < m) + h*(m < u) + cost(a, h)*(l < u)
                    distance = np.array([
                        [self.line.dist[flat(layout(row, s, slot))] for s in range(6)]
                        for row in range(len(rows))], dtype=np.int16)
                    first_slot[distance+first < front] = slot
                    last_slot[distance+last < back] = slot
                    np.minimum(front, distance+first, out=front)
                    np.minimum(back, distance+last, out=back)
                joint = front[:, :, None] + back[:, None, :]
                self.prices[i, a] = joint.min(axis=0)
                row_for = joint.argmin(axis=0)
                for s in range(6):
                    for t in range(6):
                        row = row_for[s, t]
                        self.witness[i, a, s, t] = (
                            layout(row, s, first_slot[row, s]),
                            layout(row, t, last_slot[row, t]), rows[row][:a])

    @staticmethod
    def divisions(e):
        for a in range(7):
            y = e-3-a
            if 0 <= y <= 6 and (a % 3 == 0 or y % 3 == 0):
                yield a, y

    def census(self):
        peaks = [0]*7
        worst = {}
        special = set()
        for i, j in combinations_with_replacement(range(84), 2):
            left = self.prices[i][:, :, TWIST].transpose(0, 2, 1, 3)
            right = self.prices[j][:, :, TWIST].transpose(0, 2, 3, 1)
            prices = (left[:, None, :, None]+right[None, :, None, :]).min(axis=(4, 5))
            for e in range(3, 10):
                best = np.minimum.reduce([prices[a, y]+cost(a, 6-y)+cost(6-a, y)
                                          for a, y in self.divisions(e)])
                assert best.shape == (6, 6)
                idx = np.unravel_index(best.argmax(), best.shape)
                peak = int(best[idx])
                if peak > peaks[e-3]:
                    peaks[e-3] = peak
                    worst[e] = (i, j, int(idx[1]), int(idx[0]))
                if e == 9:
                    special.update((i, j, int(b), int(a)) for a, b in zip(*np.nonzero(best > 27)))
        assert peaks == [18, 21, 24, 26, 27, 27, 28] and len(special) == 104
        for e, key in worst.items():
            tile = self.basic(key, e)
            check(tile)
            assert len(tile[2])+len(tile[3]) == peaks[e-3]
        print('128520 local configurations at each of seven quotas. Greatest lengths:', peaks)
        return special

    def plan(self, key, e):
        i, j, pi, tau = key
        return min(
            (int(self.prices[i, a, s, TWIST[tau, t]] + self.prices[j, y, t, TWIST[pi, s]])
             + cost(a, 6-y) + cost(6-a, y), a, y, s, t)
            for a, y in self.divisions(e) for s in range(6) for t in range(6))

    def basic(self, key, e):
        i, j, pi, tau = key
        price, a, y, s, t = self.plan(key, e)
        z = relative(key)
        fword, bword, source, rear = [], [], [], []
        lower = {9+x for x in SHAPES[j]}
        for base, entry in ((0, (i, a, s, TWIST[tau, t])), (9, (j, y, t, TWIST[pi, s]))):
            front, back, low = self.witness[entry]
            lower.update(base+x for x in low)
            fword.extend(shifted(self.line.prepare(flat(front)), base, 18))
            bword.extend(shifted(self.line.prepare(flat(back)), base, 18))
            source.extend(tuple(z[base+x] for x in packet) for packet in front)
            rear.extend(tuple(base+x for x in packet) for packet in back)
        assert set(source) == set(rear) and len(lower) == e
        assert all(len(set(packet) & lower) in (0, len(packet)) for packet in source)
        fword.extend(move_to_front(source, [packet for packet in rear if packet[0] in lower]))
        bword.extend(move_to_front(rear, [packet for packet in source if packet[0] not in lower]))
        assert len(fword)+len(bword) == price
        return z, e, fword, undo(bword)


def matching_relative(chords, keys):
    result = list(range(18*len(chords)))
    for (l, h), (i, j, a, b) in zip(chords, keys):
        for k in range(3):
            result[9*l+SHAPES[i][k]] = 9*h+SHAPES[j][ORDERS[a][k]]
            result[9*h+SHAPES[j][k]] = 9*l+SHAPES[i][ORDERS[b][k]]
    return tuple(result)


def guarded_pairs(nested=False):
    pairs = {}
    path = Path(__file__).with_name('irregular_paired_motif_words.txt')
    for row in path.read_text().splitlines():
        n, nesting, i, j, e, count, *moves = map(int, row.split())
        assert n == 36 and e == 18
        if nesting != int(nested):
            continue
        p = moves[:count]
        length, *q = moves[count:]
        assert length == len(q) and count+length == 108
        chords = [(0, 3), (1, 2)] if nested else [(0, 1), (2, 3)]
        z = matching_relative(chords, [(i, 33-i, 5, 5), (j, 33-j, 5, 5)])
        tile = z, e, p, undo(q)
        check(tile)
        assert all(common_cut(tile, d) for d in (9, 18, 27))
        pairs[i, j] = tile
    assert set(pairs) == {(i, j) for i in (6, 27) for j in (6, 27)}
    return pairs


def local(bank, joint, key, e):
    if e == 9 and key in joint:
        p, q, _ = joint[key]
        return relative(key), e, p, undo(q)
    if e >= 3:
        return bank.basic(key, e)
    z, _, p, q = bank.basic(key, 3)
    return z, e, p+rectangle(3-e, 15+e, 0), q


def quotas(r, b):
    t = 9*r-b
    if t == 0:
        return [9]*r
    if t > 6*r:
        full, remainder = divmod(b, 3)
        return [remainder]+[3]*full+[0]*(r-full-1)
    d = min(t, 6) if t <= 6 else 4+(t-4)%3
    changes = (t-d)//3
    allocated = [9-d]
    for _ in range(1, r):
        take = min(2, changes)
        allocated.append(9-3*take)
        changes -= take
    assert not changes
    return allocated


def build(bank, joint, pairs, keys, b):
    r = len(keys)
    n = 18*r
    if b > n//2:
        return invert(build(bank, joint, pairs, [inverse_key(k) for k in keys], n-b))
    offsets = quotas(r, b)
    assert len(offsets) == r and sum(offsets) == b
    difficult = [j for j in range(r) if offsets[j] == 9 and keys[j] in HARD]
    mates = dict(zip(difficult[::2], difficult[1::2]))
    pieces = []
    j = 0
    while j < r:
        if j in mates:
            k = mates[j]
            tile = pairs[keys[j][0], keys[k][0]]
            if k > j+1:
                inner = concatenate([local(bank, joint, keys[h], offsets[h]) for h in range(j+1, k)])
                tile = insert(tile, 18, inner)
            pieces.append(tile)
            j = k+1
        else:
            pieces.append(local(bank, joint, keys[j], offsets[j]))
            j += 1
    return concatenate(pieces)


def verify():
    bank = ExchangePrices()
    exceptions = bank.census()
    joint = adjacent_pairs(exceptions)
    pairs = guarded_pairs()
    for key, (p, q, _) in joint.items():
        assert common_cut((relative(key), 9, p, undo(q)), 9)
    rng = Random(363699)
    def random_key():
        return rng.randrange(84), rng.randrange(84), rng.randrange(6), rng.randrange(6)
    hard = sorted(HARD)
    arrays = [[hard[0], hard[1]], [hard[1], random_key(), hard[1]]]
    for i, j in pairs:
        arrays.append([(i, 33-i, 5, 5), random_key(), random_key(), (j, 33-j, 5, 5)])
    arrays.append([hard[1], random_key(), hard[0], hard[1], random_key(), random_key(), hard[1]])
    cases = [(keys, b) for keys in arrays for b in range(18*len(keys))]
    for _ in range(125):
        r = rng.randrange(2, 9)
        keys = [rng.choice(hard) if rng.randrange(3) == 0 else random_key() for _ in range(r)]
        cases.append((keys, rng.randrange(18*r)))
    turns = 0
    for keys, b in cases:
        tile = build(bank, joint, pairs, keys, b)
        expected = tuple(18*j+x for j, key in enumerate(keys) for x in relative(key))
        assert tile[0] == expected and tile[1] == b
        check(tile)
        count = len(tile[2])+len(tile[3])
        assert count <= (len(expected)**2//4+4)//3
        turns += count
    print(f'{len(cases)} physical words checked across all offsets and random layouts, {turns} turns')


if __name__ == '__main__':
    verify()
