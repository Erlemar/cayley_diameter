"""Centered sorting charts for three noncrossing chords with prepared intervals.

A child at a gap has a centered two-part chart (relative order, quota,
front word, back word), with quota divisible by three. Child charts may be
asymmetric. local_plan depends only on the six old sites and occupied gaps.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb
from random import Random

from verify_matching_starts import noncrossing
from verify_triple_tiles import turn
from wrapped4_contract_triples import compile_word
from wrapped4_general import shifted, undo
from wrapped4_intervals import check, concatenate, insert
from wrapped4_matching_packets import endpoints, matching_relabeling
from wrapped4_rotated_scattered_packets import inverted_exchange
from wrapped4_threaded_rectangles import reorder_triples


def canonical(seq):
    labels = {}
    return tuple(labels.setdefault(v, len(labels)) for v in seq)


@cache
def missing_crossings(row):
    pairs = list(endpoints(row).values())
    return sum(not (a < c < b < d or c < a < d < b)
               for (a, b), (c, d) in combinations(pairs, 2))


@cache
def next_turns(row, count):
    """All first letters of an admissible route terminating after count turns."""
    if not count or missing_crossings(row) > 3*count:
        return ()
    result = []
    for i in range(len(row)-3):
        local = row[i:i+4]
        for sign in (1, -1):
            nxt = canonical(row[:i]+local[sign:]+local[:sign]+row[i+4:])
            missing = missing_crossings(nxt)
            if missing > 3*(count-1) or (not missing and count != 1):
                continue
            if not missing or next_turns(nxt, count-1):
                result.append((sign*(i+1), nxt))
    return tuple(result)


def routes(row, count):
    if not count:
        if not missing_crossings(row):
            yield ()
        return
    for move, nxt in next_turns(row, count):
        for tail in routes(nxt, count-1):
            yield (move,)+tail


def skeleton(mate, gaps, anchors, after):
    """Keep three names of each anchor. Record the two slots of every remainder."""
    names, sources = [], {}
    for d in range(len(mate)+1):
        cut = len(names)
        if d in anchors:
            triple = [(d, i) for i in range(3)]
            names.extend(triple*2)
            cut += 3*(d in after)
            sources[d] = cut, cut+3
        elif d in gaps:
            sources[d] = cut, cut
        if d < len(mate):
            names.append(min(d, mate[d]))
    return canonical(names), sources


def target_slots(row, word, rectangle, sources):
    """Choose a half-list position for each remainder at its minimum crossing cost."""
    n = len(row)
    h = n//2
    order = list(range(n))
    for move in word:
        turn(order, move)
    assert all(row[a] == row[b] for a, b in zip(order[:h], order[h:]))
    ranks = [order.index(i) for i in range(n)]
    forbidden = set()
    if not rectangle:
        state = ranks.copy()
        for move in word:
            at = abs(move)-1
            block = state[at:at+4]
            if move > 0:
                backward = [(block[0], b) for b in block[1:] if block[0] < b]
            else:
                backward = [(a, block[-1]) for a in block[:-1] if a < block[-1]]
            for a, b in backward:
                forbidden.update(j for j in range(h+1) if a < j <= b or a < j+h <= b)
            turn(state, move)
        assert state == list(range(n))
    targets = {}
    j = 0
    for d, (a, b) in sources.items():
        need = h - sum((a <= x < b) != (a <= y < b) for x, y in endpoints(row).values())
        while j <= h:
            cost = sum(((i < a) != (r < j)) + ((i < b) != (r < j+h))
                       for i, r in enumerate(ranks))
            if j not in forbidden and cost == need:
                break
            j += 1
        if j > h:
            return None
        targets[d] = j, j+h
    return order, targets


@cache
def local_plan(mate, gaps):
    """Try two perfect anchors, a two-turn old core, then one reserved triple."""
    def find(anchors, count, allow_box=False):
        row = skeleton(mate, gaps, anchors, ())[0]
        for w in routes(row, count):
            box = allow_box and len(w) == 2 and w[0] == w[1]
            for flags in product((False, True), repeat=len(anchors)):
                after = tuple(d for d, flag in zip(anchors, flags) if flag)
                _, src = skeleton(mate, gaps, anchors, after)
                chosen = target_slots(row, w, box, src)
                if chosen is not None:
                    order, dst = chosen
                    return anchors, w, box, src, order, dst, 3*count-missing_crossings(row)
        return None
    for pair in combinations(gaps, 2):
        plan = find(pair, 10)
        if plan is not None:
            return plan
    plan = find((), 2, True)
    if plan is not None:
        return plan
    for count in (5, 6):
        for d in gaps:
            plan = find((d,), count)
            if plan is not None:
                return plan
    raise ValueError('The six positions must form a noncrossing matching.')


def interleave(order, slots):
    events = defaultdict(list)
    for d, cuts in slots.items():
        for side, cut in enumerate(cuts):
            events[cut].append((side, d))
    layout = []
    for cut in range(len(order)+1):
        layout.extend(sorted(events[cut]))
        if cut < len(order):
            layout.append(order[cut])
    return layout


def prepared_word(mate, widths):
    """Return a linear word for the old chords and the already prepared children."""
    plan = local_plan(tuple(mate), tuple(sorted(widths)))
    return lift_plan(widths, plan)


def lift_plan(widths, plan):
    """Expand a verified retained word to the actual packet widths."""
    anchors, w, box, sources, order, targets, bound = plan
    widths = {d: k-3*(d in anchors) for d, k in widths.items()}
    src = interleave(range(len(order)), sources)
    dst = interleave(order, targets)
    lookup = {}
    at = 0
    for obj in dst:
        width = widths[obj[1]] if isinstance(obj, tuple) else 1
        lookup[obj] = tuple(range(at, at+width))
        at += width
    objects = [lookup[obj] for obj in src if lookup[obj]]
    fine = [v for p in objects for v in p]
    if box:
        k = abs(w[0])-1
        left = [lookup[i] for i in (k, k+1)]
        right = [lookup[i] for i in (k+2, k+3)]
        word = inverted_exchange(objects, left, right, 0, len(fine))
        word.extend(reorder_triples(objects, sorted(objects)))
    else:
        at = 0
        heads = []
        for obj in src:
            size = len(lookup[obj])
            if isinstance(obj, tuple):
                heads.extend(range(at, at+size, 3))
            at += size
        word, _, _ = compile_word(fine, heads, w)
    assert all(abs(m) <= len(fine)-3 for m in word)
    return word, bound


ASYMMETRIC = {
    (1,0,3,2,5,4): (-2,-1,-3,2),
    (5,4,3,2,1,0): (-2,-1,-3,-2),
}


def decorate(mate, children, perfect=None, plan=None):
    """Compose centered child charts using a small or perfectly relabeled parent."""
    mate = tuple(mate)
    if not set(children) <= set(range(len(mate)+1)):
        raise ValueError('The insertion cut must lie within the parent line.')
    if perfect is None and plan is None and mate not in noncrossing(3):
        raise ValueError('A larger parent needs a perfect linear word.')
    if perfect is None and plan is None and set(children) == {3} and mate in ASYMMETRIC:
        small = mate, 3, (), undo(ASYMMETRIC[mate])
        return insert(small, 3, children[3]), 3
    n = len(mate)+sum(len(tile[0]) for tile in children.values())
    front, back, embedded, original, layout = [], [], [], [], []
    widths = {}
    for d in range(len(mate)+1):
        if d in children:
            perm, k, a, b = children[d]
            if k <= 0 or k % 3 or len(perm) != 2*k:
                raise ValueError('Each child chart must be centered at a multiple of three.')
            widths[d] = k
            layout.extend((d, d))
            at = len(embedded)
            front.extend(shifted(a, at, n))
            back.extend(shifted(b, at, n))
            embedded.extend(at+v for v in perm)
        if d < len(mate):
            original.append(len(embedded))
            embedded.append(None)
            layout.append(('host', min(d, mate[d])))
    for d, j in enumerate(mate):
        embedded[original[d]] = original[j]
    if plan is not None:
        word, bound = lift_plan(widths, plan)
    elif perfect is None:
        word, bound = prepared_word(mate, widths)
    else:
        _, word = matching_relabeling(layout, widths, perfect)
        bound = 0
    missing = comb(n//2, 2)-sum(comb(k, 2) for k in widths.values())
    assert 3*len(word) <= missing+bound
    return (tuple(embedded), n//2, front+word, undo(word)+back), bound


@cache
def six_chord_charts():
    from gzip import open as open_gzip
    from pathlib import Path
    from verify_twelve_matching_cuts import cut_mask
    valid = set(noncrossing(6))
    charts = defaultdict(list)
    with open_gzip(Path(__file__).with_name('twelve_matching_cuts.txt.gz'), 'rt') as stream:
        for line in stream:
            key, k, *letters = line.split()
            m = tuple(int(c, 16) for c in key)
            if m in valid:
                moves = list(map(int, letters))
                a, b = moves[:int(k)], moves[int(k):]
                charts[m].append((cut_mask(a, b), (m, 6, a, b)))
    return charts


def chain(nodes):
    """Sort a chain of (rooted irreducible matching, cut for its successor)."""
    from wrapped4_rooted_matchings import primitive
    blocks = []
    i = 0
    while i < len(nodes):
        mate, gap = nodes[i]
        if len(mate) == 6 and i+1 < len(nodes) and len(nodes[i+1][0]) == 6:
            nxt, at = nodes[i+1]
            old = [d+6*(d >= gap) for d in range(6)]
            pair = [old[v] for v in mate[:gap]]+[gap+v for v in nxt]+[old[v] for v in mate[gap:]]
            cut = gap+at
            tile = next(t for mask, t in six_chord_charts()[tuple(pair)] if mask & (1 << cut))
            blocks.append((tile, cut, True))
            i += 2
        else:
            blocks.append((mate, gap, False))
            i += 1
    chart = None
    for part, cut, joint in reversed(blocks):
        if joint:
            if chart is None:
                chart = part
            elif cut == len(part[0]):
                chart = concatenate((part, chart))
            else:
                chart = insert(part, cut, chart)
        else:
            perfect = primitive(part)[1] if len(part) > 6 else None
            chart, _ = decorate(part, {} if chart is None else {cut: chart}, perfect)
    return chart


def verify():
    from wrapped4_rooted_matchings import SIX, primitive
    counts = Counter()
    per_kind = Counter()
    words = turns = 0
    rng = Random(449)
    for mate in noncrossing(3):
        for mask in range(128):
            gaps = tuple(i for i in range(7) if mask & 1 << i)
            anchors, _, _, _, _, _, bound = local_plan(mate, gaps)
            counts[bound] += 1
            per_kind[len(anchors), bound] += 1
            special = (gaps == (3,) and mate in ((1,0,3,2,5,4), (5,4,3,2,1,0)))
            assert bound <= (6 if special else 3) and (bound == 6) == special
            assert len(gaps) < 5 or bound == 0
            # The prepared input has antipodal children. Vary every remainder width.
            widths = {d: rng.choice((3, 6, 9)) for d in gaps}
            names = []
            for d in range(7):
                if d in gaps:
                    names.extend([(d, i) for i in range(widths[d])]*2)
                if d < 6:
                    names.append(min(d, mate[d]))
            word, _ = prepared_word(mate, widths)
            for move in word:
                turn(names, move)
            assert names[:len(names)//2] == names[len(names)//2:]
            turns += len(word)
            words += 1
    cores = [primitive(tuple(int(c, 16) for c in key)) for key in SIX]
    for trial in range(60):
        gaps = sorted(rng.sample(range(7), rng.randrange(1, 5)))
        children = {}
        for d in gaps:
            m, u = rng.choice(cores)
            if rng.randrange(2):
                children[d] = m, len(m)//2, u, undo(u)
            else:
                # A nonmatching child with distinct front and back actions.
                from wrapped4_bridge import apply_affine
                k = 3
                f,b = [rng.choice((-2,1,3))], [rng.choice((-1,2,-3)), 1]
                target = list(range(2*k))
                before = apply_affine(target, undo(b))
                before = before[k:]+before[:k]
                p = tuple(apply_affine(before, undo(f)))
                children[d] = p, k, f, b
            check(children[d])
        chart, _ = decorate(rng.choice(noncrossing(3)), children)
        if trial % 2:
            chart, _ = decorate(rng.choice(noncrossing(3)), {rng.randrange(7): chart})
        if trial % 3 == 0:
            parent, word = rng.choice(cores)
            chart, _ = decorate(parent, {rng.randrange(len(parent)+1): chart}, word)
        check(chart)
        turns += len(chart[2])+len(chart[3])
        words += 1
    for trial in range(36):
        seq = []
        for _ in range(3+rng.randrange(6)):
            m = rng.choice(cores)[0] if trial % 2 and rng.randrange(3) == 0 else rng.choice(noncrossing(3))
            seq.append((m, rng.randrange(len(m)+1)))
        chart = chain(seq)
        check(chart)
        length = len(chart[2])+len(chart[3])
        assert 3*length <= chart[1]**2+3
        turns += length
        words += 1
    print('Local excess distribution', sorted(counts.items()), 'by anchor count', sorted(per_kind.items()))
    print(words, 'linear or physical words,', turns, 'turns.')


if __name__ == '__main__':
    verify()
