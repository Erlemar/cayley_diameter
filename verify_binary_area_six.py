"""Verify the radius-six rotation certificates for wrapped four-cycles.

A geometry lists nontrivial indecomposable components in cyclic order,
followed individually by their numbers of fixed sites. A certificate line
gives n, the rotation b, the ordinary relative permutation in base 36, its
physical sorting length, and signed one-based window starts.
"""

from collections import Counter, defaultdict, deque
from functools import cache
from gzip import open as gzip_open
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

from wrapped4_growth import all_cut_bounds, envelope


def cap(n):
    return (n * n // 4 + 4) // 3


def inversions(p):
    return sum(x > y for j, x in enumerate(p) for y in p[j + 1:])


def component_actions():
    actions = []
    for width in range(2, 8):
        for p in permutations(range(width)):
            if any(max(p[:cut]) == cut - 1 for cut in range(1, width)):
                continue
            count = inversions(p)
            travel = sum(max(0, x - i) for i, x in enumerate(p))
            if count == travel and count <= 6:
                actions.append((p, count))
    return actions


ACTIONS = component_actions()


def component_cycles(remaining=6, prefix=()):
    if remaining == 0:
        if prefix == min(prefix[i:] + prefix[:i] for i in range(len(prefix))):
            yield prefix
        return
    for action, cost in ACTIONS:
        if cost <= remaining:
            yield from component_cycles(remaining - cost, prefix + (action,))


def needs_certificate(components):
    return (len(components) > 1 and sum(map(len, components)) > 6
            and any(len(action) != 2 for action in components))


def decode_components(p):
    components, gaps = [], []
    start = right = 0
    for i, destination in enumerate(p):
        right = max(right, destination)
        if right > i:
            continue
        if start == i:
            gaps[-1] += 1
        else:
            components.append(tuple(t - start for t in p[start:i + 1]))
            gaps.append(0)
        start = i + 1
    return tuple(components), tuple(gaps)


def encode(components, gaps):
    relative = []
    for action, gap in zip(components, gaps):
        start = len(relative)
        relative.extend(start + d for d in action)
        relative.extend(range(len(relative), len(relative) + gap))
    return tuple(relative)


def orientations(components, gaps, b):
    """Yield geometry, offset, pullback of gap indices, and direction swap."""
    k = len(components)
    n = sum(map(len, components)) + sum(gaps)
    for invert in (False, True):
        blocks = (tuple(tuple(p.index(i) for i in range(len(p))) for p in components)
                  if invert else components)
        for reflect in (False, True):
            if reflect:
                blocks2 = tuple(tuple(len(p) - 1 - d for d in reversed(p))
                                for p in (blocks[-j % k] for j in range(k)))
                indices = tuple((-j - 1) % k for j in range(k))
            else:
                blocks2 = blocks
                indices = tuple(range(k))
            reverse_direction = invert != reflect
            e = n - b if reverse_direction else b
            for cut in range(k):
                order = indices[cut:] + indices[:cut]
                yield (blocks2[cut:] + blocks2[:cut], tuple(gaps[j] for j in order),
                       e, order, reverse_direction)


@cache
def canonical(components, gaps, b):
    return min(row[:3] for row in orientations(components, gaps, b))


def central_seeds():
    for components in component_cycles():
        if not needs_certificate(components):
            continue
        width = sum(map(len, components))
        k = len(components)
        for residues in product(range(3), repeat=k):
            base = width + sum(residues)
            first = base + 3 * max(0, (13 - base) // 3)
            for n in (first, first + 3):
                for extras in combinations_with_replacement(range(k), (n - base) // 3):
                    gaps = tuple(r + 3 * extras.count(i) for i, r in enumerate(residues))
                    for b in range((n - 6) // 2, (n + 7) // 2 + 1):
                        key = components, gaps, b
                        if key == canonical(*key):
                            yield key


def children(components, gaps, b):
    k = len(gaps)
    for i, j in combinations_with_replacement(range(k), 2):
        grown = list(gaps)
        grown[i] += 3
        grown[j] += 3
        yield canonical(components, tuple(grown), b + 3)


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for first in range(n + 1):
            for tail in compositions(n - first, k - 1):
                yield (first,) + tail


@cache
def local_costs():
    identity = tuple(range(8))
    costs = {identity: 0}
    queue = deque([identity])
    while queue:
        p = queue.popleft()
        for i in range(5):
            window = p[i:i + 4]
            for step in (1, 3):
                q = p[:i] + window[step:] + window[:step] + p[i + 4:]
                if q not in costs:
                    costs[q] = costs[p] + 1
                    queue.append(q)
    prices = {}
    for p, _ in ACTIONS:
        w = len(p)
        prices[p] = min(costs[identity[:i] + tuple(i + x for x in p) + identity[i + w:]]
                        for i in range(9 - w))
    return prices


def small_deletion(components, n, b):
    area = b * (n - b)
    price = (area + 4) // 3
    return any(price - (price - area - inversions(p)) % 2 + local_costs()[p] <= cap(n)
               for p in components if inversions(p) >= 2)


def narrow_cases():
    for components in component_cycles():
        if not needs_certificate(components):
            continue
        width = sum(map(len, components))
        price = sum(local_costs()[p] for p in components)
        for b in range(5):
            for n in range(20, 2 * b + 20):
                area = b * (n - b)
                rotation = area // 3 + area % 3 + 2 * int(b == 1 and (n - 1) % 3 != 0)
                if rotation + price <= cap(n):
                    continue
                if 9 * (area + 6) + 16 * n + 204 < 27 * (cap(n) + 1):
                    continue
                for gaps in compositions(n - width, len(components)):
                    if n - max(gaps) <= 12:
                        continue
                    key = components, gaps, b
                    if key == canonical(*key):
                        yield key


@cache
def majority_tables(k):
    """Supersets of all possible strictly winning coalitions on k <= 5 gaps."""
    def table(wins):
        return sum(1 << subset for subset in range(1 << k) if wins(subset))

    tables = {table(lambda s: s & (1 << i)) for i in range(5)}
    pairs = [(1 << i) | (1 << j) for i, j in combinations(range(5), 2)]
    for count in range(5):
        for chosen in combinations(pairs, count):
            if any(not (p & q) for p, q in combinations(chosen, 2)):
                continue

            def wins(s):
                size = s.bit_count()
                return (size >= 4 or (size == 3 and (31 ^ s) not in chosen)
                        or (size == 2 and s in chosen))

            tables.add(table(wins))
    return sorted(t for t in tables if not any(t != u and (t | u) == u for u in tables))


def permute_mask(mask, order):
    return sum(1 << i for i, j in enumerate(order) if mask & (1 << j))


class WordBank:
    def __init__(self):
        self.entries = defaultdict(set)
        self.exact = set()
        self.word_count = 0

    def read_line(self, line):
        fields = line.split()
        n, b = map(int, fields[:2])
        p = tuple(int(ch, 36) for ch in fields[2])
        length = int(fields[3])
        if length < 0:
            return
        word = tuple(map(int, fields[4:]))
        assert len(word) == length <= cap(n) and sorted(p) == list(range(n))
        state = [(b + x) % n for x in p]
        for turn in word:
            assert 1 <= abs(turn) <= n
            sites = [(abs(turn) - 1 + j) % n for j in range(4)]
            values = [state[j] for j in sites]
            shift = 1 if turn > 0 else 3
            for j, site in enumerate(sites):
                state[site] = values[(j + shift) % 4]
        assert state == list(range(n))
        self.word_count += 1
        components, gaps = decode_components(p)
        assert encode(components, gaps) == p and inversions(p) == 6
        key = canonical(components, gaps, b)
        self.exact.add(key)
        bounds = all_cut_bounds(envelope(n, word))
        r_only = l_only = missing = position = 0
        for j, (action, gap) in enumerate(zip(components, gaps)):
            position += len(action)
            cuts = [(position + d) % n for d in range(gap + 1)]
            right = any(bounds[d][1] <= d + b for d in cuts)
            left = any(bounds[d][0] >= d + b - n for d in cuts)
            if right and not left:
                r_only |= 1 << j
            elif left and not right:
                l_only |= 1 << j
            elif not (right or left):
                missing |= 1 << j
            position += gap
        charge = 3 * length - b * (n - b)
        for v, h, e, order, flip in orientations(components, gaps, b):
            r, l = (l_only, r_only) if flip else (r_only, l_only)
            masks = tuple(permute_mask(m, order) for m in (r, l, missing))
            index = v, tuple(d % 3 for d in h), e % 3
            self.entries[index].add((h, e, n - e, charge, *masks))

    def routes(self, components, gaps, b, balanced_growth):
        """Masks allowing the specified enlargement and any further balanced growth."""
        n = sum(map(len, components)) + sum(gaps)
        a = n - b
        limit = 3 * cap(n) - a * b
        index = components, tuple(d % 3 for d in gaps), b % 3
        pairs = set()
        for old, e, f, charge, right, left, missing in self.entries[index]:
            if e > b or f > a or charge > limit or (balanced_growth and missing):
                continue
            counts = tuple((x - y) // 3 for x, y in zip(gaps, old))
            if any(c < 0 or (c and missing & (1 << i)) for i, c in enumerate(counts)):
                continue
            need_r = sum(c for i, c in enumerate(counts) if right & (1 << i))
            need_l = sum(c for i, c in enumerate(counts) if left & (1 << i))
            if 3 * need_r <= a - f and 3 * need_l <= b - e:
                pairs.add((right, left))
                if not balanced_growth or (right, left) == (0, 0):
                    break
        return pairs

    def growing(self, key):
        masks = self.routes(*key, balanced_growth=True)
        if (0, 0) in masks:
            return True
        return all(any(not (t & (1 << r) or t & (1 << l)) for r, l in masks)
                   for t in majority_tables(len(key[0])))

    def finite(self, key):
        return key in self.exact or bool(self.routes(*key, balanced_growth=False))


def audit(bank, depth=1):
    counts = Counter()
    missing_growth, missing_point = set(), set()
    checked = set()

    def check(key, level):
        if (key, level) in checked:
            return
        checked.add((key, level))
        components, gaps, b = key
        n = sum(map(len, components)) + sum(gaps)
        if small_deletion(components, n, b) or bank.growing(key):
            counts['growing'] += 1
            return
        if n >= 20 and not bank.finite(key):
            missing_point.add(key)
        if level == depth:
            missing_growth.add(key)
            return
        counts['split'] += 1
        for child in children(*key):
            check(child, level + 1)

    for key in central_seeds():
        counts['central'] += 1
        check(key, 0)
    for key in narrow_cases():
        counts['narrow'] += 1
        if not bank.finite(key):
            missing_point.add(key)
    return counts, missing_growth, missing_point


def load_bank(files):
    bank = WordBank()
    for name in files:
        opener = gzip_open if str(name).endswith('.gz') else open
        with opener(name, 'rt') as rows:
            for line in rows:
                bank.read_line(line)
    return bank


if __name__ == '__main__':
    assert Counter(h for _, h in ACTIONS) == {1: 1, 2: 2, 3: 4, 4: 9, 5: 20, 6: 46}
    assert len(list(component_cycles())) == 137
    bank = load_bank([Path(__file__).with_name('binary_area_six_words.txt.gz')])
    counts, growth, points = audit(bank)
    print(f'{bank.word_count} signed words. {dict(counts)}.')
    assert not growth and not points, (len(growth), len(points))
