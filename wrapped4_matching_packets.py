"""Lift a perfect antipodal word through arbitrarily placed pairs of triples.

The layout lists chord names at the two occurrences of each chord or group.
Names in widths represent ordered groups of three or a multiple of three.
The other names form the core. core_word is a nonwrapping linear relabeling
of that core to two identical lists, using one turn per three new crossings.
"""
from itertools import combinations
from math import comb
from random import Random

from wrapped4_chord_branches import diagram, forest_word
from wrapped4_contract_triples import compile_word
from wrapped4_general import shifted, undo
from verify_triple_tiles import turn


def endpoints(layout):
    pairs = {}
    for i, name in enumerate(layout):
        pairs.setdefault(name, []).append(i)
    if any(len(pair) != 2 for pair in pairs.values()):
        raise ValueError('Each chord or group must occur twice')
    return pairs


def extension(pairs, core):
    """Extend the prescribed order of core chords in the two endpoint orders."""
    predecessors = {name: set() for name in pairs}
    for a, (x, y) in pairs.items():
        for b, (u, v) in pairs.items():
            if x < u and y < v:
                predecessors[b].add(a)
    for a, b in zip(core, core[1:]):
        predecessors[b].add(a)
    result = []
    while predecessors:
        try:
            ready = next(name for name, before in predecessors.items() if not before)
        except StopIteration:
            raise ValueError('The core order contradicts the endpoint orders') from None
        result.append(ready)
        del predecessors[ready]
        for before in predecessors.values():
            before.discard(ready)
    return result


def matching_relabeling(layout, widths, core_word):
    """Return the mate array and a nonwrapping relabeling to the antipode."""
    pairs = endpoints(layout)
    if not set(widths) <= set(pairs) or any(w < 3 or w % 3 for w in widths.values()):
        raise ValueError('Group widths must be positive multiples of three')
    core = [v for v in layout if v not in widths]
    for move in core_word:
        turn(core, move)
    q = len(core)//2
    if core[:q] != core[q:]:
        raise ValueError('The given word does not reach the antipodal matching')
    order = extension(pairs, core[:q])
    offset = {}
    h = 0
    for name in order:
        offset[name] = h
        h += widths.get(name, 1)
    target, starts, chord_ids = [], [], []
    for i, name in enumerate(layout):
        w = widths.get(name, 1)
        at = len(target)
        if name in widths:
            starts.extend(range(at, at+w, 3))
        k = offset[name]
        chord_ids.extend(range(k, k+w))
        k += h*(i == pairs[name][1])
        target.extend(range(k, k+w))
    relabeling, excess, _ = compile_word(target, starts, core_word)
    if excess or any(abs(move) > 2*h-3 for move in relabeling):
        raise ValueError('The supplied singleton word is not a perfect linear word')
    actual_pairs = endpoints(chord_ids)
    mate = [0]*(2*h)
    for a, b in actual_pairs.values():
        mate[a], mate[b] = b, a
    return mate, relabeling


def matching_word(layout, widths, core_word):
    mate, relabeling = matching_relabeling(layout, widths, core_word)
    h = len(mate)//2
    physical = relabeling + list(shifted(undo(relabeling), h, 2*h))
    return mate, physical


def census(h):
    """All matchings reached by decreasing the crossing count by three per turn."""
    n = 2*h
    start = tuple(range(h))*2
    visited = {start}
    layer = {start}
    sizes = []
    while layer:
        sizes.append(len(layer))
        following = set()
        for row in layer:
            pair = endpoints(row)
            def crossed(a, b):
                x, y = pair[a]
                u, v = pair[b]
                return x < u < y < v or u < x < v < y
            for at in range(n-3):
                local = row[at:at+4]
                if len(set(local)) != 4:
                    continue
                for sign in (1, -1):
                    pivot, rest = (local[0], local[1:]) if sign == 1 else (local[-1], local[:-1])
                    if all(crossed(pivot, other) for other in rest):
                        seq = row[:at]+local[sign:]+local[:sign]+row[at+4:]
                        names = {}
                        following.add(tuple(names.setdefault(x, len(names)) for x in seq))
        assert not (following & visited)
        visited.update(following)
        layer = following
    return sizes


def verify():
    rng = Random(433)
    checked = turns = 0
    for _ in range(120):
        trees = [None]*3
        for _ in range(rng.randrange(5)):
            j = rng.randrange(3)
            trees[j] = (trees[j], None) if rng.randrange(2) else (None, trees[j])
        mate = diagram(trees)
        layout = [min(i, v) for i, v in enumerate(mate)]
        widths = {}
        for k in range(rng.randrange(1, 7)):
            name = len(mate)+k
            widths[name] = rng.choice((3, 6, 9))
            for _ in range(2):
                layout.insert(rng.randrange(len(layout)+1), name)
        mate, word = matching_word(layout, widths, forest_word(trees))
        n = len(mate)
        h = n//2
        crossed = sum(a < u < b < v or u < a < v < b
                      for (a, b), (u, v) in combinations(enumerate_pairs(mate), 2))
        assert 3*len(word) == 2*(comb(h, 2)-crossed)
        state = [(v+h) % n for v in mate]
        for step in word:
            turn(state, step, cyclic=True)
        assert state == list(range(n))
        checked += 1
        turns += len(word)
    print(f'Checked {checked} packet matchings and replayed {turns:,} physical turns.')
    for h in (5, 6, 7, 8):
        print(h, census(h))


def enumerate_pairs(mate):
    return [(a, b) for a, b in enumerate(mate) if a < b]


if __name__ == '__main__':
    verify()
