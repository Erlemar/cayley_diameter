"""Centered recursive charts for every matching on twelve fixed sites.

Rows in crossing_six_gap_words.txt.gz use the literal G and N formats from
wrapped4_six_chord_join.py. Reflection identifies pairs of crossing diagrams.
For a supplied centered chart write k for its half-width and J for its length.
Insertion of the twelve-site matching adds at most zero to the sum of the
children's charges 3J-k². When the parent crossing graph is connected it
subtracts at least six. Running this module verifies all 21,288,960 choices
of labeled matching and occupied interior gaps, and replays constructed words.
"""

import gzip
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from random import Random

from verify_matching_starts import all_matchings, noncrossing
from verify_twelve_matching_cuts import all_names
from verify_triple_tiles import turn
from wrapped4_general import undo
from wrapped4_intervals import check
from wrapped4_six_chord_join import INTERIOR, catalog, insert_children, template
from wrapped4_three_chord_join import decorate, missing_crossings


def reflected(order):
    last = len(order)-1
    return tuple(last-v for v in reversed(order))


def reflected_chart(tile):
    order, quota, front, back = tile
    n = len(order)

    def word(moves):
        return tuple((n-2-abs(m))*(-1 if m > 0 else 1) for m in moves)

    return reflected(order), n-quota, word(front), word(back)


def first_component(mate):
    """Endpoints of the crossing component containing the chord at site zero."""
    unseen = {i for i, j in enumerate(mate) if i < j}
    unseen.remove(0)
    pending = [0]
    sites = []
    while pending:
        a = pending.pop()
        b = mate[a]
        sites.extend((a, b))
        reached = {i for i in unseen if (a < i < b) != (a < mate[i] < b)}
        unseen.difference_update(reached)
        pending.extend(reached)
    return sorted(sites)


@cache
def crossing_catalog():
    records = defaultdict(list)
    with gzip.open(Path(__file__).with_name('crossing_six_gap_words.txt.gz'), 'rt') as stream:
        for line in stream:
            kind, key, *args = line.split()
            mate = tuple(int(v, 16) for v in key)
            assert mate <= reflected(mate) and kind in ('G', 'N')
            row = template(mate, kind, list(map(int, args)))
            if len(first_component(mate)) == 12:
                if row.chart is not None:
                    assert charge(row.chart) <= -6
                else:
                    old_names = tuple(min(i, j) for i, j in enumerate(mate))
                    crossings = 15-missing_crossings(old_names)
                    assert row.plan[-1] <= crossings
            records[mate].append(row)
    return dict(records)


def build(mate, children):
    """Return a centered two-part chart, retaining the specified outer cut."""
    mate = tuple(mate)
    if mate in catalog():
        return insert_children(mate, children, catalog()[mate])
    reverse = reflected(mate)
    records = crossing_catalog()
    if min(mate, reverse) not in records:
        raise ValueError('The parent must be a perfect matching on twelve sites.')
    if mate <= reverse:
        return insert_children(mate, children, records[mate])
    children = {12-d: reflected_chart(t) for d, t in children.items()}
    return reflected_chart(insert_children(reverse, children, records[reverse]))


def build_components(mate):
    """Sort a half-turn matching whose crossing components all have six chords."""
    mate = tuple(mate)
    if not mate or any(j == i or not 0 <= j < len(mate) or mate[j] != i
                       for i, j in enumerate(mate)):
        raise ValueError('Supply a nonempty perfect matching as a mate array.')
    sites = first_component(mate)
    if len(sites) != 12:
        raise ValueError('Each crossing component must have six chords.')
    rank = {v: i for i, v in enumerate(sites)}
    root = tuple(rank[mate[i]] for i in sites)
    children = {}
    for d, (left, right) in enumerate(zip(sites, sites[1:]+[len(mate)]), 1):
        if right > left+1:
            start = left+1
            children[d] = build_components(tuple(v-start for v in mate[start:right]))
    return build(root, children)


@cache
def crossing_triples():
    result = defaultdict(list)
    with Path(__file__).with_name('crossing_three_gap_words.txt').open() as stream:
        for line in stream:
            kind, name, *args = line.split()
            mate = tuple(map(int, name))
            assert len(mate) == 6 and kind in ('G', 'N')
            result[mate].append(template(mate, kind, list(map(int, args))))
    return dict(result)


def build_three(mate, children):
    """Insert a three-chord matching at a cost of at most three charge units."""
    mate = tuple(mate)
    if mate in noncrossing(3):
        return decorate(mate, children)[0]
    if mate not in crossing_triples():
        raise ValueError('Supply a perfect matching on six sites.')
    return insert_children(mate, children, crossing_triples()[mate])


def verify_three():
    table = crossing_triples()
    rng = Random(467)
    configurations = words = turns = 0
    for pairs in all_matchings(tuple(range(6))):
        order = [0]*6
        for i, j in pairs:
            order[i], order[j] = j, i
        mate = tuple(order)
        for s in range(32):
            if mate in table:
                assert any(row.covers(2*s) for row in table[mate])
            else:
                assert mate in noncrossing(3)
            configurations += 1
            children = {d: arbitrary_child(rng) for d in range(1, 6) if 2*s & (1 << d)}
            tile = build_three(mate, children)
            check(tile)
            assert charge(tile) <= 3+sum(map(charge, children.values()))
            turns += len(tile[2])+len(tile[3])
            words += 1
    assert len(table) == 10 and configurations == 480
    print(f'Three-chord parents: {words} full words checked, {turns:,} turns.')


@cache
def domain(required, allowed):
    return sum(1 << s for s in range(2048)
               if (2*s & required) == required and (2*s & ~allowed) == 0)


def coverage():
    names = {tuple(int(v, 16) for v in name) for name in all_names()}
    nc, crossing = catalog(), crossing_catalog()
    assert set(crossing) == {min(m, reflected(m)) for m in names-set(nc)}
    groups = Counter()
    kinds = Counter()
    connected = 0
    for table, name in ((nc, 'noncrossing'), (crossing, 'crossing')):
        for mate, records in table.items():
            remaining = (1 << 2048)-1
            factor = 1+(name == 'crossing' and mate != reflected(mate))
            if len(first_component(mate)) == 12:
                connected += factor
            for row in records:
                hits = remaining & domain(row.required, row.allowed)
                kinds[name, row.kind] += hits.bit_count()*factor
                remaining ^= hits
            assert remaining == 0
            groups[name] += factor
    assert connected == 2830 and sum(groups.values()) == 10395
    assert sum(kinds.values()) == 10395*2048
    return groups, kinds


def arbitrary_child(rng):
    half = rng.choice((3, 6))
    n = 2*half
    moves = [m for i in range(1, n-2) for m in (i, -i)]
    front = tuple(rng.choice(moves) for _ in range(rng.randrange(5)))
    back = tuple(rng.choice(moves) for _ in range(rng.randrange(5)))
    raw = list(range(n))
    for m in undo(back):
        turn(raw, m)
    raw = raw[half:]+raw[:half]
    for m in undo(front):
        turn(raw, m)
    return tuple(raw), half, front, back


def charge(tile):
    _, half, front, back = tile
    return 3*(len(front)+len(back))-half*half


def check_insertion(mate, children, tile):
    expected = []
    parent_sites = []
    for d in range(13):
        if d in children:
            start = len(expected)
            expected.extend(start+i for i in children[d][0])
        if d < 12:
            parent_sites.append(len(expected))
            expected.append(None)
    for i, j in enumerate(mate):
        expected[parent_sites[i]] = parent_sites[j]
    assert tuple(expected) == tile[0]
    allowance = sum(map(charge, children.values()))-6*(len(first_component(mate)) == 12)
    assert 2*tile[1] == len(expected) and charge(tile) <= allowance
    check(tile)
    return len(tile[2])+len(tile[3])


def verify():
    groups, kinds = coverage()
    rng = Random(465)
    instances = 0
    total_turns = 0
    # Replay every retained packet record even when its required gaps also
    # admit a cheaper guarded chart. Reserve the two ends in some examples.
    saved = []
    for mate, rows in crossing_catalog().items():
        for row in rows:
            if row.kind == 'G' and rng.randrange(19):
                continue
            mask = row.required | (row.allowed & rng.randrange(INTERIOR+1))
            children = {d: arbitrary_child(rng) for d in range(1, 12) if mask & (1 << d)}
            for d in (0, 12):
                if rng.randrange(3) == 0:
                    children[d] = arbitrary_child(rng)
            tile = insert_children(mate, children, [row])
            total_turns += check_insertion(mate, children, tile)
            instances += 1
            if len(saved) < 24 and row.kind == 'N':
                saved.append(tile)
    # Exercise the normal constructor with asymmetrical children and a nested
    # interval on a reflected parent. Check the order as well as the endpoint.
    for child in saved:
        mate = reflected(rng.choice(tuple(crossing_catalog())))
        children = {d: arbitrary_child(rng) for d in range(13) if rng.randrange(3) == 0}
        children[rng.randrange(13)] = child
        total_turns += check_insertion(mate, children, build(mate, children))
        instances += 1
    connected = [m for m in crossing_catalog() if len(first_component(m)) == 12]
    for pieces in range(1, 10):
        mate = rng.choice(connected)
        for _ in range(1, pieces):
            at = rng.randrange(len(mate)+1)
            added = reflected(rng.choice(connected))
            wide = tuple(i+12*(i >= at) for i in mate)
            mate = wide[:at]+tuple(at+i for i in added)+wide[at:]
        tile = build_components(mate)
        assert tile[0] == mate and charge(tile) <= -6*pieces
        check(tile)
        total_turns += len(tile[2])+len(tile[3])
        instances += 1
    print('Labeled matchings', dict(groups), 'gap configurations', dict(kinds))
    print(f'{instances:,} full labeled words replayed, {total_turns:,} turns.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
    verify_three()
