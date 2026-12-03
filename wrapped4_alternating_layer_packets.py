"""Construct four-turn words for paired alternating twelve-site intervals and residual sites."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import accumulate, product
from pathlib import Path
from random import Random

from verify_guarded_charts import crossing, defect, recut
from verify_twelve_matching_cuts import matchings
from verify_triple_tiles import turn
from wrapped4_general import shifted, undo
from wrapped4_intervals import check, common_cut, insert
from wrapped4_runs import rectangle


def reversing_pair(width, left, right):
    order = list(range(2 * width))
    for i in range(width // 2):
        a = left + 2 * i
        b = width + right + width - 2 - 2 * i
        order[a], order[b] = b, a
    return tuple(order)


@cache
def records():
    packed, small = {}, {}
    for row in Path(__file__).with_name("alternating_layer_packets.txt").read_text().splitlines():
        if row.startswith("#"):
            continue
        head, *panels = row.split("|")
        kind, e, a, b, *tail = head.split()
        key = int(e), int(a), int(b)
        words = [tuple(map(int, panel.split())) for panel in panels]
        if kind == "P":
            assert len(words) == 4 and key not in packed
            packed[key] = int(tail[0]), words
        else:
            assert kind == "S" and len(words) == 2 and key not in small
            e, a, b = key
            tile = reversing_pair(6, a, b), e, *words
            check(tile)
            assert e not in (4, 5) or common_cut(tile, 6)
            small[key] = tile
    assert set(packed) == set(product(range(6, 19), range(2), range(2)))
    assert len(small) == 12
    return packed, small


def packetize(labels, lower, individual):
    result = []
    for i in range(0, 12, 3):
        packet = tuple(labels[i:i+3])
        if all(x in lower for x in packet) or all(x not in lower for x in packet):
            result.append(packet)
        elif individual:
            result.extend((x,) for x in packet)
        else:
            cut = next(j for j in (1, 2) if (packet[j] in lower) != (packet[0] in lower))
            result.extend((packet[:cut], packet[cut:]))
    return result


def gather_packets(source, requested, pairwise):
    current, moves = list(source), []
    start = area = 0
    for packet in requested:
        index = current.index(packet)
        before = current[:index]
        depth = sum(map(len, before))
        area += depth * len(packet)
        if pairwise:
            position = start + depth
            for other in reversed(before):
                position -= len(other)
                moves.extend(rectangle(len(other), len(packet), position))
        elif depth:
            moves.extend(rectangle(depth, len(packet), start))
        current.pop(index)
        start += len(packet)
    return moves, area


def build(n, bins, pairs, phases, remaining_images, b):
    """Bin starts are increasing, pairs index the bins, and residual images use residual ranks."""
    assert bins == sorted(bins) and all(0 <= v <= n-12 for v in bins)
    assert all(x+12 <= y for x, y in zip(bins, bins[1:]))
    r = len(pairs)
    assert sorted(i for pair in pairs for i in pair) == list(range(2*r))
    assert all(i < j for i, j in pairs) and len(bins) == len(phases) == 2*r
    assert set(phases) <= {0, 1}
    covered = {x for start in bins for x in range(start, start+12)}
    rest = sorted(set(range(n))-covered)
    s = len(rest)
    assert sorted(remaining_images) == list(range(s))
    relative = list(range(n))
    for i, j in zip(rest, remaining_images):
        relative[i] = rest[j]
    positive = [i for i in rest if relative[i] > i]
    fixed = [i for i in rest if relative[i] == i]
    low = max(len(positive), b-18*r)
    high = min(len(positive)+len(fixed), b-6*r)
    if low > high:
        raise ValueError("The offset is outside the ordinary quota range.")
    base = min(high, max(low, b-12*r))
    lower = {relative[i] for i in positive + fixed[:base-len(positive)]}
    delta = b-base-12*r
    quotas = []
    for _ in pairs:
        change = max(-6, min(6, delta))
        quotas.append(12+change)
        delta -= change
    assert delta == 0
    words = [[], []]
    by_start = [{}, {}]
    for (i, j), e in zip(pairs, quotas):
        a, c = phases[i], phases[j]
        slots = list(range(bins[i], bins[i]+12)) + list(range(bins[j], bins[j]+12))
        local = reversing_pair(12, a, c)
        for k, v in enumerate(local):
            relative[slots[k]] = slots[v]
        mask, panels = records()[0][e, a, c]
        lower.update(slots[k] for k in range(24) if mask >> k & 1)
        for side, panel in enumerate(panels):
            start = bins[(i, j)[side % 2]]
            band = side // 2
            labels = relative[start:start+12] if band == 0 else list(range(start, start+12))
            for move in panel:
                assert 1 <= abs(move) <= 9
                turn(labels, move)
            by_start[band][start] = packetize(labels, lower, individual=bool(s))
            words[band].extend(shifted(panel, start, n))
    assert len(lower) == b
    prepared = []
    for band in range(2):
        single = {i: [(relative[i],) if band == 0 else (i,)] for i in rest}
        locations = single | by_start[band]
        prepared.append([p for i in sorted(locations) for p in locations[i]])
    assert set(prepared[0]) == set(prepared[1])
    assert all(all((v in lower) == (packet[0] in lower) for v in packet)
               for packet in prepared[0])
    charged_area = 3*sum(map(len, words))
    for band in range(2):
        requested = [p for p in prepared[1-band] if (p[0] in lower) == (band == 0)]
        steps, area = gather_packets(prepared[band], requested, pairwise=not s)
        words[band].extend(steps)
        charged_area += area
    tile = tuple(relative), b, words[0], undo(words[1])
    check(tile)
    adjacent = b*(n-b)-defect(relative)
    length = sum(map(len, tile[2:]))
    unaligned = [e for e in quotas if e % 3]
    assert len(unaligned) <= 1
    excess = charged_area-adjacent
    assert 0 <= excess <= (12 if unaligned else 0)
    if s:
        assert 3*length <= adjacent+excess+14*(s+3*len(unaligned))
    else:
        assert 3*length == charged_area+10*len(unaligned)
    return tile, adjacent, charged_area


def check_small_exterior():
    counts = Counter()
    exceptions = set()
    for r in range(1, 5):
        n = 24*r
        cap = n*n//12+1
        for pairs in matchings(tuple(range(2*r))):
            crossings = sum(a < c < b < d or c < a < d < b
                            for j, (a, b) in enumerate(pairs) for c, d in pairs[j+1:])
            for phases in product(range(2), repeat=2*r):
                lengths = []
                for a, b in pairs:
                    for i in range(6):
                        gap = 12*(b-a) + phases[b]-phases[a]+10-4*i
                        lengths.append(min(gap, n-gap))
                prefix = [0, *accumulate(sorted(lengths))]
                for b in range(6*r):
                    adjacent = b*(n-b)-6*r-72*crossings+2*prefix[6*r-b]
                    if 3*(cap+1) <= adjacent+(16*n+204)//9:
                        exceptions.add((r, b, phases))
                    counts[r] += 1
    assert exceptions == {(1, 5, p) for p in product(range(2), repeat=2)}
    return sum(counts.values())


def check_small_words():
    small = records()[1]
    total = 0
    for a, c in ((0, 0), (0, 1), (1, 1)):
        for b, inner in ((5, 0), (10, 6), (11, 6)):
            tile = insert(small[b-inner, a, c], 6, small[inner, a, c])
            assert tile[:2] == (reversing_pair(12, a, c), b)
            check(tile)
            total += sum(map(len, tile[2:]))
            assert sum(map(len, tile[2:])) <= 49
    return total


def extract(order):
    """Find the alternating interval pairs in the containment forest of a reciprocal submatching."""
    n = len(order)
    moved = [i for i, v in enumerate(order) if i != v]
    if not moved:
        return [], [], list(order)
    inverse = [0]*n
    for i, v in enumerate(order):
        inverse[v] = i
    kinds = ["O" if min(order[i], inverse[i]) > i else
             "C" if max(order[i], inverse[i]) < i else "S" for i in moved]
    runs = sum(k != "S" and k != kinds[j-1] for j, k in enumerate(kinds))
    lengths = [(j-i-1) % n for i, j in zip(moved, moved[1:]+moved[:1])]
    empty = lengths.count(0)
    fixed_edges = sum(max(0, g-1) for g in lengths)
    chords = []
    for i in moved:
        j = order[i]
        if i < j and order[j] == i and all(not crossing((i, j), c) for c in chords):
            chords.append((i, j))
    removed = len(moved)-2*len(chords)
    assert 2*removed <= 7*(2*defect(order)-len(moved))
    stack, children = [], {}
    for chord in chords:
        a, d = chord
        while stack and stack[-1][1] < a:
            stack.pop()
        if stack:
            assert d < stack[-1][1]
            children[stack[-1]].append(chord)
        stack.append(chord)
        children[chord] = []
    good = {}
    for (a, d), row in children.items():
        if len(row) == 1:
            b, c = row[0]
            if b == a+2 and d == c+2 and order[a+1] == a+1 and order[c+1] == c+1:
                good[a, d] = (b, c)
    interior = set(good.values())
    starts = []
    for chord in chords:
        if chord in interior:
            continue
        path = [chord]
        while path[-1] in good:
            path.append(good[path[-1]])
        for i in range(1, len(path)-6, 6):
            starts.append((path[i][0], path[i+5][1]))
    bins = sorted(x for pair in starts for x in pair)
    index = {x: j for j, x in enumerate(bins)}
    pairs = [(index[a], index[b]) for a, b in starts]
    covered = {v for start in bins for v in range(start, start+12)}
    assert len(covered) == 24*len(pairs) and max(covered, default=0) < n
    for a, b in starts:
        for j in range(6):
            assert order[a+2*j] == b+10-2*j and order[b+10-2*j] == a+2*j
            assert order[a+2*j+1] == a+2*j+1 and order[b+2*j+1] == b+2*j+1
    rest = sorted(set(range(n))-covered)
    residual_rank = {v: i for i, v in enumerate(rest)}
    assert len(rest) <= 29*fixed_edges+28*empty+56*runs+86*removed+56
    return bins, pairs, [residual_rank[order[i]] for i in rest]


def check_extraction():
    rng = Random(474)
    count = groups = moves = 0
    for trial in range(150):
        chords = rng.randrange(8, 54)
        n = 4*chords
        order = [2*(2*chords-1-i//2) if i % 2 == 0 else i for i in range(n)]
        for _ in range(trial % 9):
            a, b = rng.sample(range(n), 2)
            order[a], order[b] = order[b], order[a]
        order = recut(order, rng.randrange(n))
        bins, pairs, residual = extract(order)
        count += 1
        groups += len(pairs)
        if pairs:
            low = sum(i < v for i, v in enumerate(order))
            high = sum(i <= v for i, v in enumerate(order))
            b = min(high, max(low, n//2))
            tile, _, _ = build(n, bins, pairs, [0]*len(bins), residual, b)
            assert tile[0] == tuple(order)
            moves += sum(map(len, tile[2:]))
    assert groups > 100
    return count, groups, moves


def check_margin():
    """Check the coefficient arithmetic in (475) without floating-point rounding."""
    delta = Fraction(3, 10**12)
    u = Fraction(3, 10**6)
    assert u*u == 3*delta
    runs = 4*u+120*delta
    fixed_edges = 6*delta+120*delta+90*runs
    removed = 7*u/2
    empty = 12*delta+4*runs+7*removed
    residual = 29*fixed_edges+28*empty+56*runs+86*removed
    assert residual == 12099*u+337350*delta < Fraction(37, 1000)
    assert (57*residual-1)/4 < Fraction(278, 1000) < Fraction(2, 3)-delta


def verify():
    check_margin()
    profile, count, turns = {}, 0, 0
    for e, a, c in records()[0]:
        tile, adjacent, charged_area = build(24, [0, 12], [(0, 1)], [a, c], [], e)
        length = sum(map(len, tile[2:]))
        assert adjacent == e*(24-e)-6
        profile[e] = max(profile.get(e, 0), 3*length-adjacent)
        count += 1
        turns += length
    assert [profile[e] for e in range(6, 19)] == [0, 22, 22, 0, 16, 16, 0, 16, 16, 0, 22, 22, 0]
    rng = Random(472)
    for trial in range(360):
        r = 1+trial%5
        s = 0 if trial%3 == 0 else rng.randrange(1, 24)
        n = 24*r+s
        gaps = [0]*(2*r+1)
        for _ in range(s):
            gaps[rng.randrange(len(gaps))] += 1
        bins = [12*j+v for j, v in enumerate(accumulate(gaps[:-1]))]
        items = list(range(2*r))
        rng.shuffle(items)
        pairs = [tuple(sorted(items[i:i+2])) for i in range(0, 2*r, 2)]
        phases = rng.choices((0, 1), k=2*r)
        residual = rng.sample(range(s), s)
        p = sum(i < v for i, v in enumerate(residual))
        f = sum(i == v for i, v in enumerate(residual))
        b = rng.randint(6*r+p, 18*r+p+f)
        tile, _, _ = build(n, bins, pairs, phases, residual, b)
        count += 1
        turns += sum(map(len, tile[2:]))
    small_moves = check_small_words()
    cases = check_small_exterior()
    examples, groups, nested_moves = check_extraction()
    print(f"{count} labeled words, {turns:,} four-turns. All 52 packet preparations passed.")
    print(f"{cases:,} exterior cases and nine boundary words ({small_moves} turns) verified.")
    print(f"{examples} perturbed diagrams, {groups} interval pairs extracted, {nested_moves:,} turns replayed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
