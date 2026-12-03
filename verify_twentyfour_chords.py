"""Verify all 208,012 noncrossing matchings as physical 24-site parent diagrams.

The physical parent may choose its starting cut. The children can be arbitrary
centered charts with two positive three-divisible bands. All fallback words
are checked on their labels. The proof never uses a failed word search.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from verify_matching_starts import noncrossing
from verify_triple_tiles import turn
from wrapped4_intervals import check, common_cut, insert_many
from wrapped4_six_chord_join import catalog
from wrapped4_three_chord_join import decorate, missing_crossings, skeleton


def rotate(mate, offset):
    n = len(mate)
    return tuple((mate[(i+offset) % n]-offset) % n for i in range(n))


def reflect(mate):
    return tuple(len(mate)-1-v for v in reversed(mate))


def intervals(mate, width):
    n = len(mate)
    return [s for s in range(n)
            if all((mate[(s+i) % n]-s) % n < width for i in range(width))]


def remove(mate, starts):
    n = len(mate)
    kept = [i for i in range(n) if all((i-d) % n >= 6 for d in starts)]
    ranks = {v: j for j, v in enumerate(kept)}
    return tuple(ranks[mate[i]] for i in kept), kept


def compressed_options(mate, ears, extra=None):
    n = len(mate)
    for a, b in combinations(ears, 2):
        if b-a < 6 or n-b+a < 6:
            continue
        if extra is not None and any(0 < (extra-d) % n < 6 for d in (a, b)):
            continue
        core, kept = remove(mate, (a, b))
        cuts = []
        for d in (a, b) if extra is None else (a, b, extra):
            k = d
            while k not in kept:
                k = (k+1) % n
            cuts.append(kept.index(k))
        for s in range(12):
            root = rotate(core, s)
            mask = sum(1 << j for j in {(d-s) % 12 for d in cuts})
            yield root, mask
            if mask & 1:
                yield root, mask-1+(1 << 12)


def certificates():
    seeds = defaultdict(set)
    for m, rows in catalog().items():
        seeds[m].update(t.required for t in rows if t.kind == 'E')
    chart = None
    path = Path(__file__).with_name('twentyfour_chord_words.txt')
    for line in path.read_text().splitlines():
        kind, name, mask_text, *values = line.split()
        mask = int(mask_text)
        m = tuple(int(c, 36) for c in name)
        values = list(map(int, values))
        if kind == 'E':
            a = [d for d in range(13) if mask & 1 << d]
            assert m in seeds and 0 <= mask < 1 << 13
            row, _ = skeleton(m, a, a, ())
            assert 3*len(values) == missing_crossings(row)
            state = list(row)
            for move in values:
                assert 1 <= abs(move) <= len(row)-3
                turn(state, move)
            assert state[:len(row)//2] == state[len(row)//2:]
            seeds[m].add(mask)
        elif kind == 'G':
            split, *w = values
            assert len(m) == 24 and 0 <= split <= len(w) <= 48 and chart is None
            chart = m, 12, w[:split], w[split:]
            check(chart)
            assert all(common_cut(chart, d) for d in range(24) if mask & 1 << d)
        else:
            raise ValueError('Unknown certificate type')
    return seeds, chart


def decomposition(mate, seeds):
    if intervals(mate, 12):
        return 'six plus six'
    ears = intervals(mate, 6)
    if not ears:
        return 'primitive twelve'
    if any(not intervals(remove(mate, [a])[0], 6) for a in ears):
        return 'primitive nine and three'
    if any(any(required & ~mask == 0 for required in seeds[m])
           for m, mask in compressed_options(mate, ears)):
        return 'six with two three-chord children'
    return 'guarded exceptional orbit'


def verify():
    seeds, exceptional = certificates()
    mate = exceptional[0]
    covered = Counter()
    for d in range(24):
        if common_cut(exceptional, d):
            covered['guard'] += 1
        else:
            assert any(any(required & ~mask == 0 for required in seeds[m])
                       for m, mask in compressed_options(mate, intervals(mate, 6), d))
            covered['reserved packet'] += 1
    # Direct labeled check of simultaneous insertion using the exceptional word.
    gaps = [d for d in range(24) if common_cut(exceptional, d)]
    child, _ = decorate(noncrossing(3)[0], {})
    grown = insert_many(exceptional, [(d, child) for d in gaps])
    check(grown)
    assert 3*(len(grown[2])+len(grown[3]))-grown[1]**2 <= 3*len(gaps)

    seen = set()
    counts, sizes = Counter(), Counter()
    for m in noncrossing(12):
        if m in seen:
            continue
        orbit = {p for s in range(24) for p in (rotate(m, s), reflect(rotate(m, s)))}
        k = decomposition(m, seeds)
        if k == 'guarded exceptional orbit':
            assert mate in orbit
        seen.update(orbit)
        counts[k] += 1
        sizes[k] += len(orbit)
    assert sum(sizes.values()) == len(seen) == 208012
    print('Dihedral orbits:', dict(counts))
    print('Labeled matchings:', dict(sizes))
    print('Exceptional cuts:', dict(covered), 'enlarged word:', len(grown[2])+len(grown[3]))


if __name__ == '__main__':
    verify()
