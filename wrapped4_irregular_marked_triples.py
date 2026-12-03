"""Verify cycle prices and construct the words for irregular marked triples."""

from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from random import Random

import numpy as np

from verify_triple_tiles import turn
from wrapped4_antipodal_thirds import inversions
from wrapped4_bridge import apply_affine
from wrapped4_general import inverse_lift, outgoing_counts, shifted, target, undo
from wrapped4_scattered_three_blocks import (
    NineSiteBank, ORDERS, cycles, mixed_middle, progress, stationary_word,
)


SHAPES = tuple(combinations(range(9), 3))
TWIST = np.array([[ORDERS.index(tuple(p[j] for j in o)) for o in ORDERS] for p in ORDERS])
BLANK_ORDERS = tuple(permutations(range(6)))
SWAPPED = np.array([BLANK_ORDERS.index(b[3:]+b[:3]) for b in BLANK_ORDERS])


class LocalPrices:
    def __init__(self):
        self.line = NineSiteBank()
        self.values = np.full((84, 3, 6, 6), 100, dtype=int)
        self.witness = {}
        for i, shape in enumerate(SHAPES):
            blanks = tuple(sorted(set(range(9))-set(shape)))
            groups = [tuple(blanks[k] for k in row) for row in BLANK_ORDERS]
            def packed(g, slot, order):
                return g[:3*slot]+tuple(shape[k] for k in order)+g[3*slot:]
            costs = np.array([[[self.line.dist[packed(g, s, order)] for order in ORDERS]
                               for s in range(3)] for g in groups])
            for swap, s, t in product((False, True), range(3), range(3)):
                right = costs[SWAPPED] if swap else costs
                joint = 3*(costs[:, s, :, None]+right[:, t, None, :])
                cheapest = joint.argmin(axis=0)
                best = joint.min(axis=0)
                for e in (0, 3, 6):
                    credit, amounts = progress(e, s, t, swap)
                    candidate = best-credit
                    current = self.values[i, e//3]
                    for a, b in zip(*np.nonzero(candidate < current)):
                        g = groups[cheapest[a, b]]
                        back = g[3:]+g[:3] if swap else g
                        low = g[:amounts[0]]+g[3:3+amounts[1]]
                        assert set(amounts) <= {0, 3}
                        self.witness[i, e, a, b] = (packed(g, s, ORDERS[a]),
                                                   packed(back, t, ORDERS[b]), low)
                    np.minimum(current, candidate, out=current)
        assert np.all(self.values % 3 == 0)

    def words(self, shape, e, a, b):
        first, last, low = self.witness[shape, e, a, b]
        return self.line.prepare(first), self.line.prepare(last), set(low)


def representatives(matrices):
    """Retain dominating matrices; left and right twists can be freely relabeled."""
    unique = np.unique(np.asarray(matrices).reshape(-1, 36), axis=0)
    kept = set()
    for flat in unique:
        if np.any(np.all(unique >= flat, axis=1) & np.any(unique > flat, axis=1)):
            continue
        matrix = flat.reshape(6, 6)
        key = min(matrix[p][:, q].tobytes() for p, q in product(TWIST, repeat=2))
        kept.add(key)
    return [np.frombuffer(key, dtype=unique.dtype).reshape(6, 6) for key in sorted(kept)]


def verify_cycles(values):
    letters = representatives(values//3-np.array([3, 1, 3])[None, :, None, None])
    assert len(letters) == 25
    current = letters
    expected_cycles = [2, 2, 3, 4, 4, 4, 5, 6, 6, 7]
    expected_entries = [5, 5, 6, 7, 7, 8, 9, 9, 10, 11]
    for size in range(2, 12):
        products = np.stack([(x[:, :, None]+y[t][None, :, :]).min(axis=1)
                             for x, y, t in product(current, letters, TWIST)])
        closed = int(products[:, np.arange(6), TWIST].min(axis=-1).max())
        entry = int(products.max())
        assert (closed, entry) == (expected_cycles[size-2], expected_entries[size-2])
        if size < 11:
            current = representatives(products)
        print(f'{size} bins: worst closed price {closed}, worst prescribed endpoints {entry}')


def pair_profiles(values):
    """Check all allocations of a given lower quota between exchanged triples."""
    bad = set()
    shapes_bad = set()
    largest = np.zeros(5, dtype=int)
    for i, j in combinations_with_replacement(range(84), 2):
        left = values[i][:, :, TWIST].transpose(0, 2, 1, 3)
        right = values[j][:, :, TWIST].transpose(0, 2, 3, 1)
        price = (left[:, None, :, None]+right[None, :, None, :]).min(axis=(4, 5))
        for total in range(5):
            best = np.minimum.reduce([price[a, total-a] for a in range(3) if 0 <= total-a < 3])
            largest[total] = max(largest[total], int(best.max()))
            if total == 2:
                for a, b in zip(*np.nonzero(best > 9)):
                    bad.add((i, j, int(b), int(a)))
                    shapes_bad.add((i, j))
    assert largest.tolist() == [18, 15, 12, 15, 18]
    assert len(shapes_bad) == 100 and len(bad) == 104
    print('128520 unordered-shape/ordered-internal cases, 104 over nine at the central quota')
    return bad


def adjacent_pairs(bad):
    """Replay every ordered exceptional pair on its actual eighteen labeled sites."""
    expected = bad | {(j, i, b, a) for i, j, a, b in bad}
    words = {}
    longer = set()
    for line in Path(__file__).with_name('irregular_adjacent_pair_words.txt').read_text().splitlines():
        i, j, a, b, count, *rest = map(int, line.split())
        front = rest[:count]
        length, *back = rest[count:]
        key = (i, j, a, b)
        assert len(back) == length and key in expected and key not in words
        left, right = SHAPES[i], SHAPES[j]
        relative = list(range(18))
        for k in range(3):
            relative[left[k]] = 9+right[ORDERS[a][k]]
            relative[9+right[k]] = left[ORDERS[b][k]]
        image = relative.copy()
        original, rear = list(range(18)), list(range(18))
        for move in front:
            assert 1 <= abs(move) <= 15
            turn(original, move)
            turn(image, move)
        for move in back:
            assert 1 <= abs(move) <= 15
            turn(rear, move)
        assert image == rear[9:]+rear[:9]
        lower = set(original[:9])
        assert set(left) <= lower and not {9+x for x in right} & lower
        if count+length > 26:
            assert count+length == 28
            longer.add(key)
        words[key] = (front, back, lower)
    assert set(words) == expected and len(words) == 202
    assert longer == {(6, 27, 5, 5), (27, 6, 5, 5)}
    return words


def price_cycle(values, shapes, cycle, quotas, internal):
    """Condition on one state to minimize the sum all the way around a cycle."""
    best = None
    for start in range(6):
        states = {start: (0, ())}
        for j, i in enumerate(cycle):
            previous = cycle[j-1]
            table = values[shapes[i], quotas[i]//3]
            dest = {}
            for s in ([start] if j == len(cycle)-1 else range(6)):
                dest[s] = min((cost+int(table[s, TWIST[internal[previous], u]]), order+(s,))
                              for u, (cost, order) in states.items())
            states = dest
        if best is None or states[start] < best:
            best = states[start]
    return best


def allocations(m, fixed, width, p, b):
    choices = []
    for e in range(b % 3, width+1, 3):
        local = 3*len(stationary_word(width, e))-e*(width-e)
        for stationary in range(0, fixed+1, 3):
            delta = b-3*p-e-stationary-3*m
            if abs(delta) <= 3*m:
                assert delta % 3 == 0
                choices.append((2*abs(delta)+local, abs(delta), e, stationary, delta))
    _, _, e, stationary, delta = min(choices)
    k = abs(delta)//3
    changed = 6 if delta > 0 else 0
    return e, stationary, [changed]*k+[3]*(m-k)


def build(bank, g, shapes, internal, spacers, width, b, adjacent=None):
    """Sort an input at an ordinary width; spacers count extra stationary triples."""
    m = len(g)
    assert sorted(g) == list(range(m)) and all(i != j for i, j in enumerate(g))
    assert len(shapes) == len(internal) == len(spacers) == m
    assert width >= 21 and all(v >= 0 for v in spacers)
    starts = []
    n = 0
    for v in spacers:
        starts.append(n)
        n += 9+3*v
    last = n
    n += width
    p = sum(i < v for i, v in enumerate(g))
    coarse_defect = sum(abs(i-v) for i, v in enumerate(g))-inversions(g)
    e, stationary, quotas = allocations(m, 3*sum(spacers), width, p, b)
    rows = list(cycles(g))
    total_price = 0
    orders = {}
    joint = {}
    for row in rows:
        variants = [quotas.copy()]
        if len(row) == 2:
            i, j = row
            quota_sum = quotas[i]+quotas[j]
            key = (shapes[i], shapes[j], internal[i], internal[j])
            if (adjacent and j == i+1 and not spacers[i] and quota_sum == 6
                    and key in adjacent and sum(map(len, adjacent[key][:2])) <= 26):
                joint[i] = adjacent[key]
                continue
            variants = []
            for a in (0, 3, 6):
                if 0 <= quota_sum-a <= 6:
                    trial = quotas.copy()
                    trial[i], trial[j] = a, quota_sum-a
                    variants.append(trial)
        (price, picked), quotas = min((price_cycle(bank.values, shapes, row, q, internal), q)
                                      for q in variants)
        total_price += price
        orders.update(zip(row, picked))
    front, back, wind, widths = [], [], [], []
    relative = list(range(n))
    for i, j in enumerate(g):
        lo = starts[i]
        marks = SHAPES[shapes[i]]
        for k, pos in enumerate(marks):
            relative[lo+pos] = starts[j]+SHAPES[shapes[j]][ORDERS[internal[i]][k]]
        if i in joint or i-1 in joint:
            first = i if i in joint else i-1
            fw, bw, combined = joint[first]
            lower = {v-9*(i-first) for v in combined}
            if first == i:
                front.extend(shifted(fw, lo, n))
                back.extend(shifted(bw, b+lo, n))
                widths.extend([9, 9])
                total_price += 3*(len(fw)+len(bw))-81+9
        else:
            prev = g.index(i)
            t = TWIST[internal[prev], orders[prev]]
            fw, bw, lower = bank.words(shapes[i], quotas[i], orders[i], t)
            front.extend(shifted(fw, lo, n))
            back.extend(shifted(bw, b+lo, n))
            if i < j:
                lower.update(marks)
            widths.extend([3]*3)
        wind.extend(int(v in lower) for v in range(9))
        use = min(stationary, 3*spacers[i])
        stationary -= use
        wind.extend(int(v < use) for v in range(3*spacers[i]))
        widths.extend([3]*spacers[i])
    assert stationary == 0
    front.extend(shifted(stationary_word(width, e), last, n))
    wind.extend(int(v >= width-e) for v in range(width))
    widths.extend(v for v in (e, width-e) if v)
    assert sum(wind) == b
    lift = [y+b-n*s for y, s in zip(relative, wind)]
    target_chart = inverse_lift(apply_affine(list(range(n)), back))
    remaining = [target(target_chart, v) for v in apply_affine(lift, front)]
    local = 3*len(stationary_word(width, e))-e*(width-e)
    assert sum(outgoing_counts(lift)) == b*(n-b)-9*coarse_defect+sum(inversions(ORDERS[a]) for a in internal)
    assert 3*(len(front)+len(back))+sum(outgoing_counts(remaining)) == b*(n-b)-9*coarse_defect+total_price+local
    word = front+mixed_middle(remaining, b, widths)+undo(back)
    physical = [(y+b) % n for y in relative]
    for move in word:
        turn(physical, move, True)
    assert physical == list(range(n)) and len(word) <= (n*n//4+4)//3
    return len(word)


def examples(bank, bad):
    rng = Random(51247)
    words = turns = 0
    for m in (2, 3, 4, 5, 6, 7, 9, 12):
        for _ in range(18):
            g = list(range(m))
            while any(i == v for i, v in enumerate(g)):
                rng.shuffle(g)
            internal = [rng.randrange(6) for _ in g]
            shapes = [rng.randrange(84) for _ in g]
            spacers = [rng.randrange(3) for _ in g]
            width = rng.randrange(21, 36)
            p = sum(i < v for i, v in enumerate(g))
            for row in cycles(g):
                if len(row) == 2:
                    i, j = sorted(row, key=shapes.__getitem__)
                    if (shapes[i], shapes[j], internal[i], internal[j]) in bad:
                        shapes[i] = SHAPES.index((0, 3, 6))
            n = 9*m+3*sum(spacers)+width
            for b in {3*p, n-3*(m-p), n//2, n//2+1, rng.randrange(3*p, n-3*(m-p)+1)}:
                turns += build(bank, g, shapes, internal, spacers, width, b)
                words += 1
    print(f'{words} complete physical words, {turns} turns on distinct labels')


def adjacent_examples(bank, words):
    tested = count = 0
    arrangements = [(key, pair) for key, pair in sorted(words.items())
                    if sum(map(len, pair[:2])) <= 26]
    for k, ((i, j, a, b), _) in enumerate(arrangements):
        shape, internal = [i, j], [a, b]
        width = 21+k%7
        tested += build(bank, [1, 0], shape, internal, [0, k%3],
                        width, (18+3*(k%3)+width)//2, words)
        count += 1
    # Several independent joint preparations can be made before the same middle.
    for k in range(12):
        keys = [arrangements[(27*k+11*j)%len(arrangements)][0] for j in range(3)]
        shapes = [v for i, j, _, _ in keys for v in (i, j)]
        internal = [v for _, _, a, b in keys for v in (a, b)]
        tested += build(bank, [1, 0, 3, 2, 5, 4], shapes, internal, [0]*6, 23, 38, words)
        count += 1
    print(f'{count} additional physical words using adjacent bins, {tested} turns')


if __name__ == '__main__':
    bank = LocalPrices()
    verify_cycles(bank.values)
    exceptions = pair_profiles(bank.values)
    examples(bank, exceptions)
    adjacent_examples(bank, adjacent_pairs(exceptions))
