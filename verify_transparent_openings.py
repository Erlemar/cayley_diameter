"""Check the extra one-band comparisons and the opening-run stable gatherings."""
from itertools import permutations
from random import Random

from verify_chained_comparisons import Comparison, chains, nested
from verify_guarded_charts import chart_depths
from verify_reciprocal_comparisons import features, generated
from wrapped4_binary_excess import binary_word, inversions, labeled
from wrapped4_bridge import rotate_linear
from wrapped4_runs import rectangle


def extra_tests(p):
    sites, gaps, _, h, z = features(p)
    m = len(sites)
    if not m:
        return [], 0, 0
    inv = dict(zip(p, range(len(p))))
    kinds = ['O' if i < min(p[i], inv[i]) else 'C' if i > max(p[i], inv[i]) else 'S' for i in sites]
    incidences = sum((int(kinds[i] == 'S')+int(kinds[(i+1) % m] == 'S'))
                     for i in range(m) if not gaps[i])
    stops = 0
    candidates = []
    visited = set()
    for i in range(m):
        before = (i-1) % m
        if kinds[i] != 'O' or not gaps[before]:
            continue
        at = i
        constrained = [before]
        jumps = 0
        while True:
            assert at not in visited
            visited.add(at)
            nxt = (at+1) % m
            if gaps[at]:
                constrained.append(at)
            if kinds[nxt] == 'S':
                stops += 1
                if len(gaps[at]) % 3 == 1 and gaps[nxt]:
                    last = gaps[nxt][0]
                    c = Comparison(gaps[before][-1], last, last, tuple(constrained+[nxt]), jumps)
                    candidates.append((c, inv[sites[nxt]] > sites[nxt]))
                break
            if kinds[nxt] != 'O' or len(gaps[at]) % 3 != 1 or gaps[nxt]:
                break
            at = (nxt+1) % m
            if kinds[at] != 'O':
                break
            jumps += 1
    return candidates, stops, incidences


def inspect(p):
    if all(i == j for i, j in enumerate(p)):
        return 0, 0, 0, 0
    total = ends = one_band = 0
    replayed = hidden_zero = descending = 0
    for row in (p, [len(p)-1-v for v in reversed(p)]):
        gaps, old, h, z, bad = chains(row)
        extra, stops, incidences = extra_tests(row)
        m = len(gaps)
        empty = sum(not g for g in gaps)
        d = sum(max(0, len(g)-1) for g in gaps)
        sites = [i for i, j in enumerate(row) if i != j]
        ears = [(i, j) for k, (i, j) in enumerate(zip(sites, sites[1:]+sites[:1]))
                if row[i] == j and row[j] == i and i < j and not gaps[k-1]
                and not gaps[(k+1) % m]]
        hidden_zero += sum(j == i+1 for i, j in ears)
        total += len(old)
        ends += stops
        one_band += len(extra)
        for parity in range(2):
            chosen = {i for i, j in enumerate(row) if i < j}
            chosen.update(v for i, gap in enumerate(gaps) if i % 2 == parity for v in gap)
            good = [set() for _ in range(2)]
            bands = chart_depths(row, chosen, 0)
            for band, group in zip(good, bands):
                for (_, first, a), (last, second, b) in zip(group, group[1:]):
                    if first < second and (a-b) % 3 == 0:
                        band.add((first, last, second))
            for c, front in extra:
                if m-1 in c.gaps or (c.first in chosen) != front:
                    continue
                assert (c.first, c.last, c.source) in good[int(not front)]
                replayed += 1
            for i, j in ears:
                if j != i+2:
                    continue
                band = bands[int(i+1 not in chosen)]
                t = next(t for t, item in enumerate(band) if item[0] == j)
                assert band[t-1][0:2] == (i+1, i+1) and band[t][1] == i
                assert band[t][2] == band[t-1][2]-1
                assert t == 1 or band[t-2][1] <= i-1
                descending += 1
    # Each unexposed zero-gap ear was counted in the two reflected diagrams.
    assert total >= m-3*h-2*z-2*empty-bad+(2*h-ends)+incidences+hidden_zero
    assert one_band >= ends-2*incidences-4*(d-bad)
    return one_band, replayed, hidden_zero, descending


def binary_examples(rng):
    turns = 0
    for _ in range(160):
        gaps = [rng.randrange(5) for _ in range(rng.randrange(3, 16))]
        bits = ''.join('1'+'0'*g for g in gaps)
        count = bits.count('0')//3*3
        if not count:
            continue
        end = 0
        while bits[:end].count('0') < count:
            end += 1
        group = bits[:end]
        before = rng.randrange(10)
        after = max(12-len(group), 0)+rng.randrange(4)
        total = '1'*before+group+'1'*after
        word = binary_word(group, start=before)+rectangle(before, count, 0)
        a = labeled(total)
        for move in word:
            rotate_linear(a, move)
        assert a == sorted(a)
        assert 3*len(word)-inversions(total) <= (len(group)+40)//3
        turns += len(word)
    return turns


if __name__ == '__main__':
    rng = Random(54279)
    total = hits = cases = hidden = descending = 0
    long = [nested([1, 0]*i+[1, 2]+[1, 2]*(i+1)) for i in range(1, 16)]
    for examples in (permutations(range(8)), (generated(rng) for _ in range(1800)), long):
        for p in examples:
            n, r, z, e = inspect(p)
            total += n
            hits += r
            hidden += z
            descending += e
            cases += 1
    print(f'{cases} diagrams in two orientations, {total} one-band extensions, {hits} replayed away from the seam')
    print(f'{hidden} reflected zero-gap ears, {descending} verified descending comparisons')
    print(f'Opening-run packet replays used {binary_examples(rng)} physical turns')
