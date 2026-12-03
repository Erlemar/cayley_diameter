"""Sort permuted three-site bins with independent internal orders.

The coarse map and the order within each source bin are position-to-target
maps. Physical letters are signed one-based starts, positive for a left turn.
"""
from collections import Counter, deque
from functools import cache
from itertools import combinations, permutations, product
from random import Random

from wrapped4_bin_offsets import short
from wrapped4_bridge import rotate_linear
from wrapped4_chord_families import small_word
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_intervals import physical_word
from wrapped4_triple_tiles import INVERSES, UNITS


def compose(a, b):
    return UNITS.index(tuple(UNITS[a][i] for i in UNITS[b]))


@cache
def six_site_words():
    identity = tuple(range(6))
    words = {identity: ()}
    queue = deque([identity])
    while queue:
        state = queue.popleft()
        for letter in (1, -1, 2, -2, 3, -3):
            dest = list(state)
            rotate_linear(dest, letter)
            dest = tuple(dest)
            if dest not in words:
                words[dest] = words[state] + (letter,)
                queue.append(dest)
    assert len(words) == 720
    return words


@cache
def exchange(a, b):
    """Swap two neighboring triples, applying a,b to their respective orders."""
    dest = tuple(3+i for i in UNITS[b]) + UNITS[a]
    return six_site_words()[dest]


@cache
def split_correction(a, b, c):
    """First and second multipliers on the shared bin of a two-edge path."""
    return min(((t, compose(INVERSES[t], b)) for t in range(6)),
               key=lambda pair: len(exchange(a, pair[0])) + len(exchange(pair[1], c)))


def crossing_graph(lift):
    m = len(lift)
    adj = [set() for _ in lift]
    for i, j in combinations(range(m), 2):
        if lift[i] > lift[j] or lift[j] > lift[i]+m:
            adj[i].add(j)
            adj[j].add(i)
    return adj


def coarse_exchanges(lift):
    """Bubble adjacent affine descents, recording the two original bin names."""
    m = len(lift)
    values = list(lift)
    names = list(range(m))
    events = []
    while True:
        before = len(events)
        for i in range(m):
            j = (i+1) % m
            period = m if j == 0 else 0
            if values[i] <= values[j]+period:
                continue
            events.append((i, names[i], names[j]))
            values[i], values[j] = values[j]+period, values[i]-period
            names[i], names[j] = names[j], names[i]
        if len(events) == before:
            assert values == list(range(m))
            return events


def short_augmentations(adj):
    """Eliminate augmenting paths of one or three edges."""
    free = set(range(len(adj)))
    pairs = []
    while True:
        direct = next(((u, v) for u in sorted(free) for v in sorted(adj[u] & free)), None)
        if direct is not None:
            u, v = direct
            pairs.append((u, v))
        else:
            longer = next(((j, u, v) for j, (a, b) in enumerate(pairs)
                           for u in sorted(adj[a] & free) for v in sorted(adj[b] & free)
                           if u != v), None)
            if longer is None:
                return pairs, sorted(free)
            j, u, v = longer
            a, b = pairs[j]
            pairs[j] = (u, a)
            pairs.append((b, v))
        free.difference_update((u, v))


def add_third_vertices(adj, pairs, free):
    """Give different unmatched vertices different neighboring matched edges."""
    owner = {}

    def place(u, seen):
        for j, (a, b) in enumerate(pairs):
            if j in seen or (a not in adj[u] and b not in adj[u]):
                continue
            seen.add(j)
            if j not in owner or place(owner[j], seen):
                owner[j] = u
                return True
        return False

    for u in free:
        place(u, set())
    return owner


def gate_word(lift, shape, preferred=None):
    m = len(lift)
    adj = crossing_graph(lift)
    events = coarse_exchanges(lift)
    when = {frozenset((a, b)): t for t, (_, a, b) in enumerate(events)}
    assert len(when) == len(events) == sum(map(len, adj))//2
    if preferred is None:
        pairs, free = short_augmentations(adj)
    else:
        pairs = list(preferred)
        used = [i for pair in pairs for i in pair]
        assert len(used) == len(set(used)) and all(b in adj[a] for a, b in pairs)
        free = sorted(set(range(m)) - set(used))
    thirds = add_third_vertices(adj, pairs, free)
    corrections = [{} for _ in events]
    wanted = [INVERSES[v] for v in shape]
    for j, (a, b) in enumerate(pairs):
        t = when[frozenset((a, b))]
        if j not in thirds:
            corrections[t].update({a: wanted[a], b: wanted[b]})
            continue
        u = thirds[j]
        center, leaf = (a, b) if a in adj[u] else (b, a)
        left_time, right_time = t, when[frozenset((center, u))]
        left, right = leaf, u
        if left_time > right_time:
            left_time, right_time = right_time, left_time
            left, right = right, left
        first, last = split_correction(wanted[left], wanted[center], wanted[right])
        corrections[left_time].update({left: wanted[left], center: first})
        corrections[right_time].update({right: wanted[right], center: last})

    out = []
    for u in sorted(set(free) - set(thirds.values())):
        if adj[u]:
            t = min(when[frozenset((u, v))] for v in adj[u])
            corrections[t][u] = wanted[u]
        else:
            dest = UNITS[wanted[u]] + (3, 4, 5)
            out.extend(shifted(six_site_words()[dest], 3*u, 3*m))
    for (start, a, b), changes in zip(events, corrections):
        word = exchange(changes.get(a, 0), changes.get(b, 0))
        out.extend(shifted(word, 3*start, 3*m))
    return out


def separate_word(lift, shape):
    m = len(lift)
    threes = m//3
    if (m-3*threes) % 2:
        threes -= 1
    sizes = [3]*threes + [2]*((m-3*threes)//2)
    at = 0
    out = []
    for size in sizes:
        tile = short(tuple(shape[at:at+size]), 0)
        out.extend(shifted(physical_word(tile), 3*at, 3*m))
        at += size
    for start, _, _ in coarse_exchanges(lift):
        out.extend(shifted(exchange(0, 0), 3*start, 3*m))
    return out


def sorting_word(y, shape):
    """Return the shorter of the two constructive bounds for this coarse map."""
    if len(y) < 3 or sorted(y) != list(range(len(y))) or len(shape) != len(y):
        raise ValueError("Expected a permutation of at least three triple bins.")
    if any(v not in range(6) for v in shape):
        raise ValueError("Internal orders are lexicographic ranks in S3.")
    lift = minimum_lift(y)
    gates = gate_word(lift, shape)
    separate = separate_word(lift, shape)
    return gates if len(gates) <= len(separate) else separate


def relative_graph(order):
    """Check the degree formula using strict arc crossings in a derangement."""
    m = len(order)
    positive = [j > i for i, j in enumerate(order)]
    assert all(i != j for i, j in enumerate(order))
    p = sum(positive)
    lift = [j+p-m*positive[i] for i, j in enumerate(order)]
    adj = crossing_graph(lift)
    upper = set(i for i in range(m) if positive[i] and positive[order.index(i)])
    lower = set(i for i in range(m) if not positive[i] and not positive[order.index(i)])
    crossings = [0]*m
    for i, k in combinations(range(m), 2):
        if positive[i] != positive[k]:
            continue
        a, b = sorted((i, order[i]))
        c, d = sorted((k, order[k]))
        if a < c < b < d or c < a < d < b:
            crossings[i] += 1
            crossings[k] += 1
    q = p*(m-p) - sum(map(len, adj))//2
    assert 2*q == m+len(upper)+len(lower)+sum(crossings)
    for i, neighbors in enumerate(adj):
        a, b = sorted((i, order[i]))
        inside = set(range(a+1, b))
        balance = len(upper & inside)-len(lower & inside)
        degree = m-p+balance if positive[i] else p-balance
        assert len(neighbors) == degree-1-crossings[i] >= m-q-1
    return p, q, lift, adj


def replay(y, shape, word):
    m = len(y)
    state = [3*t+j for t, u in zip(y, shape) for j in UNITS[u]]
    for move in word:
        assert 1 <= abs(move) <= 3*m
        indices = [(abs(move)-1+i) % (3*m) for i in range(4)]
        old = [state[k] for k in indices]
        for i, k in enumerate(indices):
            state[k] = old[(i+(1 if move > 0 else -1)) % 4]
    assert state == list(range(3*m))


def verify():
    matrix = [[len(exchange(a, b))-3 for b in range(6)] for a in range(6)]
    assert matrix == [[0,1,1,2,2,3], [1,2,2,1,1,2], [1,2,2,1,1,2],
                      [2,1,1,2,2,3], [2,1,1,2,2,3], [3,2,2,3,3,2]]
    path_costs = Counter()
    for a, b, c in product(range(6), repeat=3):
        first, last = split_correction(a, b, c)
        assert compose(first, last) == b
        path_costs[matrix[a][first]+matrix[last][c]] += 1
    assert [path_costs[k] for k in range(6)] == [1, 22, 80, 83, 27, 3]
    for k, bound in [(2, 6), (3, 8)]:
        for shape in product(range(6), repeat=k):
            word = physical_word(short(shape, 0))
            replay(range(k), shape, word)
            assert len(word) <= bound

    ranks = 0
    for m in range(3, 9):
        for order in permutations(range(m)):
            if any(i == j for i, j in enumerate(order)):
                continue
            p, q, lift, adj = relative_graph(order)
            assert p*(m-p)-q == sum(outgoing_counts(lift))
            if m-q >= 2 and m >= 7:
                pairs, free = short_augmentations(adj)
                assert len(pairs) >= m-q-1
                if len(pairs) == m-q-1 and m-q >= 3:
                    assert len(add_third_vertices(adj, pairs, free)) >= 2
            ranks += 1

    rng = Random(16903)
    samples = turns = exact = 0
    for m in range(7, 33):
        for _ in range(20):
            if _ < 5 and m % 2 == 0:
                # All chords nested. Odd half-size gives two odd cliques.
                order = list(reversed(range(m)))
            else:
                order = list(range(m))
                while any(i == j for i, j in enumerate(order)):
                    rng.shuffle(order)
            p, q, lift, adj = relative_graph(order)
            y = [v % m for v in lift]
            assert minimum_lift(y) == lift
            shape = [rng.randrange(6) for _ in range(m)]
            word = sorting_word(y, shape)
            replay(y, shape, word)
            assert len(word) <= ((3*m)**2//4+4)//3
            samples += 1
            turns += len(word)
            if m % 4 == 0 and order == list(reversed(range(m))):
                pairs = [(i, i+1) for i in range(0, m, 2)]
                # Each chosen pair has a reduced six-site normalization.
                good = [(a,b) for a,b in product(range(6), repeat=2)
                        if 3*matrix[a][b] == inversions(UNITS[a])+inversions(UNITS[b])]
                shape = [v for _ in pairs for v in rng.choice(good)]
                word = gate_word(lift, shape, preferred=pairs)
                replay(y, shape, word)
                fine = [3*lift[i]+j for i, u in enumerate(shape) for j in UNITS[u]]
                assert 3*len(word) == sum(outgoing_counts(fine))
                exact += 1
    print(f"{ranks} derangements, {samples} labeled words, {turns} turns, {exact} exact cases")


def inversions(order):
    return sum(a > b for a, b in combinations(order, 2))


@cache
def reverse_three(a, b, c):
    dest = tuple(6+i for i in UNITS[c]) + tuple(3+i for i in UNITS[b]) + UNITS[a]
    return tuple(sign*(start+1) for start, sign in small_word(dest))


def grouped_exchanges(lift, groups):
    """Gather each specified decreasing triple using reduced coarse swaps.

    Its cyclic source span is disjoint from the spans of the other groups.
    Events contain the coarse start and the names of two or three bins.
    """
    m = len(lift)
    names = list(range(m))
    values = list(lift)
    events = []

    def value(i):
        turn, pos = divmod(i, m)
        return values[pos]+turn*m

    def swap(i, record=True):
        j, k = i % m, (i+1) % m
        assert value(i) > value(i+1)
        if record:
            events.append((j, (names[j], names[k])))
        carry = m if k == 0 else 0
        values[j], values[k] = values[k]+carry, values[j]-carry
        names[j], names[k] = names[k], names[j]

    for group in groups:
        start, middle, end = group
        middle = start+(middle-start) % m
        end = start+(end-start) % m
        assert start < middle < end and value(start) > value(middle) > value(end)
        cut = value(middle)
        others = [i for i in range(start, end+1) if i not in (start, middle, end)]
        low = [names[i % m] for i in others if value(i) < cut]
        high = [names[i % m] for i in others if value(i) > cut]
        for i, label in enumerate(low+list(group)+high, start):
            pos = i+(names.index(label)-i) % m
            assert pos <= end
            for j in range(pos-1, i-1, -1):
                swap(j)
        at = start+len(low)
        events.append((at % m, group))
        for j in (at, at+1, at):
            swap(j, record=False)
    for at, a, b in coarse_exchanges(values):
        events.append((at, (names[a], names[b])))
    return events


def chord_partition(crossed):
    """Avoid all forbidden links by minimizing conditional expectations."""
    r = len(crossed)
    sizes = ([3] if r % 2 else []) + [2]*((r-3*(r % 2))//2)
    at = 0
    links = []
    for size in sizes:
        links.extend(combinations(range(at, at+size), 2))
        at += size

    def score(assigned, remaining):
        k = len(remaining)
        scale = max(k, 1)*max(k-1, 1)
        degrees = [len(row & remaining) for row in crossed]
        twice_edges = sum(degrees[v] for v in remaining)
        total = 0
        for a, b in links:
            if b < len(assigned):
                total += scale*(assigned[b] in crossed[assigned[a]])
            elif a < len(assigned):
                total += degrees[assigned[a]]*(scale//k)
            else:
                total += twice_edges
        return total

    assigned = []
    remaining = set(range(r))
    while remaining:
        v = min(sorted(remaining), key=lambda u: score(assigned+[u], remaining-{u}))
        assigned.append(v)
        remaining.remove(v)
    if any(assigned[b] in crossed[assigned[a]] for a, b in links):
        return None
    at = 0
    out = []
    for size in sizes:
        out.append(assigned[at:at+size])
        at += size
    return out


def chord_word(mates, shape):
    """Sort the half-turn after matching arbitrarily ordered three-site bins."""
    m = len(mates)
    r = m//2
    assert r >= 2 and len(shape) == m == 2*r
    assert all(j != i and mates[j] == i for i, j in enumerate(mates))
    chords = [(i, j) for i, j in enumerate(mates) if i < j]
    crossed = [set() for _ in chords]
    for i, j in combinations(range(r), 2):
        a, b = chords[i]
        c, d = chords[j]
        if a < c < b < d:
            crossed[i].add(j)
            crossed[j].add(i)
    count = sum(map(len, crossed))//2
    lift = [j+r-m*(j > i) for i, j in enumerate(mates)]
    adj = crossing_graph(lift)
    parts = chord_partition(crossed)
    if parts is None:
        word = (gate_word(lift, shape) if r == 3 and count == 1
                else separate_word(lift, shape))
        assert len(word) <= 3*r*r
        return word, count, False

    pairs = set()
    groups = []
    for part in parts:
        names = sorted(i for j in part for i in chords[j])

        def perfect(vertices):
            if not vertices:
                return []
            a = vertices[0]
            for b in vertices[1:]:
                if b in adj[a]:
                    tail = perfect([v for v in vertices[1:] if v != b])
                    if tail is not None:
                        return [frozenset((a, b))]+tail
            return None

        matching = perfect(names)
        if matching is not None:
            pairs.update(matching)
        else:
            assert len(names) == 6
            cyclic = names+names
            for i in range(6):
                group = tuple(cyclic[i:i+3])
                if all(b in adj[a] for a, b in combinations(group, 2)):
                    groups.append(group)
    assert 2*len(pairs)+3*len(groups) == m
    out = []
    for start, group in grouped_exchanges(lift, groups):
        if len(group) == 3:
            local = reverse_three(*(INVERSES[shape[v]] for v in group))
        elif frozenset(group) in pairs:
            local = exchange(*(INVERSES[shape[v]] for v in group))
        else:
            local = exchange(0, 0)
        out.extend(shifted(local, 3*start, 3*m))
    assert len(out) <= 3*r*r-6*count
    return out, count, True


def verify_chords():
    local = Counter()
    for a, b, c in product(range(6), repeat=3):
        word = reverse_three(a, b, c)
        replay([2, 1, 0], [INVERSES[a], INVERSES[b], INVERSES[c]], word)
        # Apply the word to identity to check the labeled nine-site multiplier.
        v = list(range(9))
        for move in word:
            rotate_linear(v, move)
        expected = [6+i for i in UNITS[c]] + [3+i for i in UNITS[b]] + list(UNITS[a])
        area = inversions(expected)
        assert v == expected and len(word) == area//3+area % 3
        local[len(word)-9] += 1
    assert [local[i] for i in range(5)] == [1, 41, 101, 67, 6]

    def matchings(vertices):
        if not vertices:
            yield []
            return
        a = vertices[0]
        for b in vertices[1:]:
            for tail in matchings([v for v in vertices[1:] if v != b]):
                yield [(a, b)]+tail

    rng = Random(31517)
    checked = exact = turns = 0
    for r in (2, 3, 4, 5, 6, 7, 10, 15, 40):
        m = 2*r
        if r <= 5:
            diagrams = matchings(list(range(m)))
        else:
            layouts = [list(range(m)), list(range(0, m, 2))+list(range(m-1, 0, -2))]
            layouts.append([v for i in range(r) for v in (i, m-1-i)])
            for _ in range(18):
                layout = list(range(m))
                rng.shuffle(layout)
                layouts.append(layout)
            diagrams = [zip(layout[::2], layout[1::2]) for layout in layouts]
        for diagram in diagrams:
            mates = [None]*m
            for a, b in diagram:
                mates[a], mates[b] = b, a
            y = [(v+r) % m for v in mates]
            for shape in ([rng.randrange(6) for _ in mates], [5]*m):
                word, count, partitioned = chord_word(mates, shape)
                replay(y, shape, word)
                turns += len(word)
                checked += 1
                assert len(word) <= 3*r*r
                threshold = r*(r-1) if r % 2 else r-1
                denominator = r+3 if r % 2 else 1
                if count*denominator < threshold:
                    assert partitioned
                if partitioned and all(v == 5 for v in shape):
                    assert len(word) == 3*r*r-r-6*count
                    exact += 1
    print(f"{checked} matched-bin words, {turns} turns, {exact} exact reversals")


if __name__ == "__main__":
    verify()
    verify_chords()
