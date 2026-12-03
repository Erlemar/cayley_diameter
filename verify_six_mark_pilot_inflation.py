"""Replay the six-exit pilot and price the two chosen live-site expansions."""

from collections import Counter
import json
from pathlib import Path

from verify_claude_six_mark_cut import F, G, colors, pilot, validate
from verify_marked_live_halves import rectangle, replay


PILOT = Path(__file__).with_name("CLAUDE_six_mark_pilot22_certificates.jsonl")


def transform_word(word, n, sense, offset):
    # Reflection sends the last site of a four-window to its new first site.
    correction = -3 if sense < 0 else 0
    return [sense * (1 if g > 0 else -1) *
            (1 + (offset + sense * (abs(g) - 1) + correction) % n) for g in word]


def expand_word(word, starts, widths, row):
    """Exchange whole packets, keeping their token names and internal order."""
    n = len(row)
    size = sum(widths)
    expanded = [None] * size
    for i in range(n):
        for j in range(widths[i]):
            expanded[(starts[i] + j) % size] = (i, j)
    assert None not in expanded
    original = list(range(n))
    lifted = []
    incident = mutual = 0
    for g in word:
        i = abs(g) - 1
        tokens = [original[(i + j) % n] for j in range(4)]
        pivot = tokens[0] if g > 0 else tokens[-1]
        passive = tokens[1:] if g > 0 else tokens[:3]
        pivot_weight = (widths[pivot]-1)//3
        passive_weight = sum((widths[t]-1)//3 for t in passive)
        incident += 3*pivot_weight + passive_weight
        mutual += pivot_weight * passive_weight
        sides = (widths[pivot], sum(widths[t] for t in passive))
        if g < 0:
            sides = sides[::-1]
        first = expanded.index((tokens[0], 0))
        moves = rectangle(first, *sides, size)
        expanded = replay(expanded, moves)
        lifted.extend(moves)
        original = replay(original, [g])
        for t in tokens:
            j0 = expanded.index((t, 0))
            assert all(expanded[(j0+j) % size] == (t, j) for j in range(widths[t]))
    assert len(lifted) - len(word) == incident + 3 * mutual
    return lifted, [row[t] for t, _ in expanded]


def inflate(record, f, g):
    n = record["n"]
    source, _ = colors(n, record["marks"])
    assert (source[f], source[g]) == (F, G)
    return inflate_many(record,[int(i in (f,g)) for i in range(n)])


def inflate_many(record, weights):
    n = record["n"]
    source, target = colors(n, record["marks"])
    assert len(weights)==n and all(type(v) is int and v>=0 for v in weights)
    assert all(not weights[i] for i in record["marks"])
    assert sum(w for i,w in enumerate(weights) if source[i]==F) == sum(
        w for i,w in enumerate(weights) if source[i]==G)
    widths = [1+3*w for w in weights]
    size = sum(widths)
    starts = []
    last = 0
    for w in widths:
        starts.append(last)
        last += w
    marks = [starts[i] for i in record["marks"]]
    target_starts, target_widths = [0]*n, [0]*n
    for i in range(n):
        j = (i + n//2) % n
        target_starts[j] = (starts[i] + size//2) % size
        target_widths[j] = widths[i]
    big_source, big_target = colors(size, marks)
    for sites, lengths, row, expected in ((starts, widths, source, big_source),
                                           (target_starts, target_widths, target, big_target)):
        for i in range(n):
            assert all(expected[(sites[i]+h) % size] == row[i] for h in range(lengths[i]))
    u, end = expand_word(record["source_word"], starts, widths, source)
    v, other = expand_word(record["target_word"], target_starts, target_widths, target)
    assert replay(big_source, u) == end and replay(big_target, v) == other
    assert end == other
    assert all(sum(end[i] == c and end[i-1] != c for i in range(size)) == 1 for c in (F,G))
    return tuple(marks), len(u) + len(v) - len(record["source_word"]) - len(record["target_word"])


def count_live_exchanges(record):
    counts = Counter()
    for row, word in zip(colors(record["n"], record["marks"]),
                         (record["source_word"], record["target_word"])):
        for g in word:
            window = [row[(abs(g) - 1 + j) % len(row)] for j in range(4)]
            pivot = window[0] if g > 0 else window[-1]
            for t in window[1:] if g > 0 else window[:3]:
                if min(pivot,t) >= F:
                    counts["same" if t == pivot else "opposite"] += 1
                elif max(pivot,t) >= F:
                    counts["mark-live"] += 1
            row = replay(row, [g])
    return counts


def crossing_ledger(record):
    """Use source indices as token names at both ends, including across the half-turn."""
    n = record["n"]
    mark = record["marks"][0]
    travel = Counter()
    meetings = Counter()
    signed = Counter()
    difference = -n//2
    for side, word in ((1, record["source_word"]), (-1, record["target_word"])):
        shift = 0 if side == 1 else n//2
        row = [(i-shift) % n for i in range(n)]
        for g in word:
            block = [row[(abs(g)-1+j) % n] for j in range(4)]
            step = 1 if g > 0 else -1
            p, rest = (block[0], block[1:]) if g > 0 else (block[-1], block[:3])
            for q in rest:
                travel[p] += 1
                travel[q] += 1
                meetings[tuple(sorted((p,q)))] += 1
                if mark in (p,q):
                    displacement = side * step * (1 if mark == p else -1)
                    difference += displacement
                    signed[q if mark == p else p] += displacement
            row = replay(row,[g])
    assert difference % n == 0
    return travel, meetings, signed, difference//n


def main():
    rows = [json.loads(s) for s in PILOT.read_text().splitlines()]
    reps = {tuple(row["marks"]): row for row in rows}
    assert len(rows) == len(reps) == 16
    costs = Counter(validate(r) for r in rows)
    assert costs == {39:4, 41:12}
    images = {}
    for family in pilot():
        row = reps[family["marks"]]
        for member in family["members"]:
            marks = member["marks"]
            assert marks not in images
            words = {k: transform_word(row[k], 22, member["sense"], member["offset"])
                     for k in ("source_word","target_word")}
            images[marks] = validate(dict(n=22, marks=marks, **words))
    assert len(images) == 56
    print("Physical replay of all 56 six-exit placements:", sorted(Counter(images.values()).items()))

    extra = Counter()
    best = Counter()
    affordable = Counter()
    unrestricted = []
    for row in rows:
        source, _ = colors(22, row["marks"])
        travel, meetings, signed, winding = crossing_ledger(row)
        live = [i for i,c in enumerate(source) if c in (F,G)]
        per_placement = {}
        all_six = True
        for f,c in enumerate(source):
            if c == F:
                for g,h in enumerate(source):
                    if h == G:
                        marks, cost = inflate(row,f,g)
                        mutual = meetings[tuple(sorted((f,g)))]
                        assert signed[f] + signed[g] - 1 == 2*winding
                        assert cost == travel[f] + travel[g] + 3*mutual
                        assert mutual == 0
                        all_six &= cost == 6
                        extra[cost] += 1
                        per_placement[marks] = min(per_placement.get(marks,cost),cost)
        best.update(per_placement.values())
        affordable[len([c for c in per_placement.values() if c == 6])] += 1
        if all_six and all(meetings[(i,j)] == 0 for i in live for j in live if i < j):
            unrestricted.append(tuple(row["marks"]))
        fs = [i for i in live if source[i] == F]
        gs = [i for i in live if source[i] == G]
        for chosen in ((fs[0],fs[0],gs[-1],gs[-1]),
                       (fs[1],fs[1],fs[4],gs[0],gs[2],gs[-1]), tuple(live)):
            weights = [chosen.count(i) for i in range(22)]
            _, actual = inflate_many(row,weights)
            k = len(chosen)//2
            assert sum(weights[i]*signed[i] for i in live) == k*(1+2*winding)
            predicted = sum(weights[i]*travel[i] for i in live)
            predicted += 3*sum(weights[i]*weights[j]*meetings[(i,j)]
                               for i in live for j in live if i<j)
            assert actual == predicted
    assert extra == {6:760, 8:200, 10:64} and best == {6:43, 8:8, 10:1}
    print("All 1,024 lifts have matching endpoints. Extra turns:", sorted(extra.items()))
    print("Uniform all-size insertion of balanced triples at arbitrary live sites:", unrestricted)
    print("Affordable individual gap-pair directions per representative:", sorted(affordable.items()))
    assert unrestricted == [(3,4,5,6,7,8),(3,4,5,7,8,9),(3,4,5,8,9,10),
                            (3,4,6,7,8,9),(4,5,6,7,8,9)]
    assert affordable == {2:7,3:7,4:2}
    print("Another 48 multi-triple inflations match their signed and unsigned ledgers.")

    base = reps[(3,4,5,6,7,8)]
    loop = dict(base,source_word=base["source_word"] + [3,-3])
    counts = count_live_exchanges(loop)
    assert validate(loop) == 41 and counts == {"mark-live":54}
    source,_ = colors(22,base["marks"])
    prices = {(f,g): inflate(loop,f,g)[1] for f,c in enumerate(source) if c==F
              for g,h in enumerate(source) if h==G}
    assert set(prices.values()) == {6,8}
    print("No live-live exchanges, yet literal inflation costs eight at",
          min(pair for pair, cost in prices.items() if cost == 8))


if __name__ == "__main__":
    main()
