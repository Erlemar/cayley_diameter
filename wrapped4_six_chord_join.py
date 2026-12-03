"""Certified insertion at arbitrary gaps of any six-chord noncrossing matching.

The compressed text contains one certificate per line. All turns use signed
one-based starts. G supplies a guarded chart, E reserves three chord names at
each marked gap and gives a perfect word, N also specifies its allowed gaps
and its placements of the remainders. The outer line has sites 0 to 11.
"""
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from math import comb
from pathlib import Path
from random import Random

from verify_matching_starts import noncrossing
from verify_triple_tiles import turn
from wrapped4_general import undo
from wrapped4_intervals import check, common_cut, concatenate, insert_many
from wrapped4_three_chord_join import decorate, missing_crossings, skeleton, target_slots


INTERIOR = (1 << 12)-2


@dataclass
class Certificate:
    kind: str
    required: int
    allowed: int
    chart: tuple | None = None
    plan: tuple | None = None

    def covers(self, mask):
        return (mask & self.required) == self.required and (mask & ~self.allowed) == 0


def gaps(mask):
    if mask & ~INTERIOR:
        raise ValueError('The reported mask must use the eleven interior cuts.')
    return tuple(i for i in range(1, 12) if mask & (1 << i))


def template(mate, kind, args):
    n = len(mate)
    half = n//2
    interior = (1 << n)-2
    if n not in (6, 12):
        raise ValueError('A local template needs three or six chords.')
    if kind == 'G':
        split, *moves = args
        cap = 4 if n == 6 else 12
        if not 0 <= split <= len(moves) <= cap:
            raise ValueError('Invalid chart lengths')
        tile = mate, half, moves[:split], moves[split:]
        check(tile)
        allowed = sum(1 << d for d in range(1, n) if common_cut(tile, d))
        return Certificate(kind, 0, allowed, chart=tile)
    if kind == 'E':
        required, *moves = args
        allowed, flags = interior, 0
    elif kind == 'N':
        required, allowed, flags, *moves = args
    else:
        raise ValueError('Unknown certificate type')
    assert allowed & ~interior == 0 and required & ~allowed == 0
    assert 0 <= flags < 1 << required.bit_count()
    anchors = gaps(required)
    after = [d for i, d in enumerate(anchors) if flags & (1 << i)]
    row, src = skeleton(mate, gaps(allowed), anchors, after)
    assert all(1 <= abs(m) <= len(row)-3 for m in moves)
    state = list(row)
    for m in moves:
        turn(state, m)
    assert state[:len(row)//2] == state[len(row)//2:]
    extra = 3*len(moves)-missing_crossings(row)
    old_names = tuple(min(i, j) for i, j in enumerate(mate))
    old_crossings = comb(half, 2)-missing_crossings(old_names)
    assert 0 <= extra <= (0 if kind == 'E' else 3+old_crossings)
    chosen = target_slots(row, moves, False, src)
    assert chosen is not None
    order, dst = chosen
    plan = anchors, moves, False, src, order, dst, extra
    return Certificate(kind, required, allowed, plan=plan)


@cache
def catalog():
    records = defaultdict(list)
    path = Path(__file__).with_name('noncrossing_six_gap_words.txt.gz')
    with gzip.open(path, 'rt') as stream:
        for line in stream:
            kind, key, *values = line.split()
            mate = tuple(int(c, 16) for c in key)
            records[mate].append(template(mate, kind, list(map(int, values))))
    assert set(records) == set(noncrossing(6))
    return records


def build(mate, children):
    """Insert centered positive three-divisible charts, including at the two ends."""
    mate = tuple(mate)
    if mate not in catalog():
        raise ValueError('Supply a noncrossing matching on twelve sites and valid cuts.')
    return insert_children(mate, children, catalog()[mate])


def insert_children(mate, children, records):
    """Use a certified chart or relabeling for the requested interior gaps."""
    n = len(mate)
    if not set(children) <= set(range(n+1)):
        raise ValueError('Each insertion must use a gap of the parent line.')
    if any(k <= 0 or k % 3 or 2*k != len(p) for p, k, _, _ in children.values()):
        raise ValueError('Each child needs two equal positive three-divisible bands.')
    inside = {d: t for d, t in children.items() if 0 < d < n}
    mask = sum(1 << d for d in inside)
    row = next(t for t in records if t.covers(mask))
    if row.chart is not None:
        chart = insert_many(row.chart, list(inside.items()))
    else:
        anchors, moves, box, src, order, dst, extra = row.plan
        actual_src = {d: pos for d, pos in src.items() if d in inside}
        actual_dst = {d: pos for d, pos in dst.items() if d in inside}
        plan = anchors, moves, box, actual_src, order, actual_dst, extra
        chart, _ = decorate(mate, inside, plan=plan)
    parts = ([children[0]] if 0 in children else [])+[chart]
    if n in children:
        parts.append(children[n])
    return concatenate(parts)


def verify():
    rows = catalog()
    tot = Counter(t.kind for records in rows.values() for t in records)
    covered = Counter()
    examples = []
    rng = Random(452)
    for m, records in rows.items():
        for k in range(2048):
            row = next(t for t in records if t.covers(k << 1))
            covered[row.kind] += 1
            if row.kind == 'N':
                examples.append((m, k << 1))
        examples.append((m, rng.randrange(2048) << 1))
    assert sum(covered.values()) == 132*2048
    from wrapped4_rooted_matchings import SIX, primitive
    perfect = [primitive(tuple(int(c, 16) for c in key)) for key in SIX]
    tested = turns = 0
    for m, mask in examples:
        children = {}
        for d in range(13):
            if 0 < d < 12 and not mask & (1 << d):
                continue
            if d in (0, 12) and rng.randrange(3):
                continue
            if rng.randrange(3):
                p, u = rng.choice(perfect)
                children[d] = (p, len(p)//2, u, undo(u))
            else:
                small, _ = decorate(rng.choice(noncrossing(3)), {})
                children[d] = small
        chart = build(m, children)
        check(chart)
        charge = 3*(len(chart[2])+len(chart[3]))-chart[1]**2
        assert charge <= sum(3*(len(a)+len(b))-k*k for _, k, a, b in children.values())
        tested += 1
        turns += len(chart[2])+len(chart[3])
    print('Certificates', dict(tot), 'configurations', dict(covered))
    print(tested, 'physical words;', turns, 'turns.')


if __name__ == '__main__':
    verify()
