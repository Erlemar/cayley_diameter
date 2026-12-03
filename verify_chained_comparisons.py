"""Verify the open-site chains and the exact fixed-color quota in (340)--(343)."""

from dataclasses import dataclass
from itertools import permutations
from random import Random

from verify_guarded_charts import chart_depths, defect
from verify_reciprocal_comparisons import features, generated


@dataclass(frozen=True)
class Comparison:
    first: int
    last: int               # Order coordinate of the second request.
    source: int             # Original source of the second request.
    gaps: tuple
    jumps: int


def chains(p):
    sites, gaps, _, h, z = features(p)
    m = len(sites)
    if not m:
        return gaps, [], h, z, 0
    inverse = dict(zip(p, range(len(p))))
    types = ['O' if i < min(p[i], inverse[i]) else
             'C' if i > max(p[i], inverse[i]) else 'S' for i in sites]
    bad = sum(bool(gap) and len(gap) % 3 != 1 and a == b != 'S'
              for a, b, gap in zip(types, types[1:]+types[:1], gaps))
    found = []
    visited = set()
    for first in range(m):
        before = (first-1) % m
        if types[first] != 'O' or not gaps[before]:
            continue
        at = first
        used = [before]
        jumps = 0
        while True:
            assert at not in visited
            visited.add(at)
            following = (at+1) % m
            if gaps[at]:
                used.append(at)
            if types[following] == 'C':
                a, b = sites[at], sites[following]
                if p[a] == b and p[b] == a:
                    found.append(Comparison(gaps[before][-1], b, a, tuple(used), jumps))
                break
            if types[following] != 'O' or len(gaps[at]) % 3 != 1:
                break
            if gaps[following]:
                last = gaps[following][0]
                found.append(Comparison(gaps[before][-1], last, last,
                                        tuple(used+[following]), jumps))
                break
            at = (following+1) % m
            if types[at] != 'O':
                break
            jumps += 1
    assert sum(c.jumps for c in found) <= sum(not g for g in gaps)
    return gaps, found, h, z, bad


def assign(gaps, selected, quota):
    """Balance constrained fixed sites by a prefix and fill the free gaps."""
    used = {j for c in selected for j in c.gaps}
    constrained = sorted(x for j in used for x in gaps[j])
    free = sorted(x for j, gap in enumerate(gaps) if j not in used for x in gap)
    size = len(constrained)
    assert size <= 2*min(quota, size+len(free)-quota)
    chosen = {x for j in used if j % 2 for x in gaps[j]}
    half = size//2
    for x in constrained:
        if len(chosen) == half:
            break
        chosen.symmetric_difference_update([x])
    assert len(chosen) == half
    chosen.update(free[:quota-half])
    assert len(chosen) == quota
    return chosen


def realized(p, selected, chosen):
    bands = chart_depths(p, chosen | {i for i, x in enumerate(p) if i < x}, 0)
    verified = [set() for _ in bands]
    for correct, band in zip(verified, bands):
        for (_, a, r), (last, b, s) in zip(band, band[1:]):
            if a < b and (s-r) % 3 == 0:
                correct.add((a, last, b))
    hits = 0
    for c in selected:
        if c.first < c.source <= c.last:
            hits += (c.first, c.last, c.source) in verified[c.first not in chosen]
    return hits


def inspect(p, rng):
    n = len(p)
    rg = [n-1-x for x in reversed(p)]
    g, a, h, z, j = chains(p)
    f, b, hh, zz, jj = chains(rg)
    if not g:
        return 0, 0, 0, 0
    m = len(g)
    empty = sum(not row for row in g)
    d = sum(max(0, len(row)-1) for row in g)
    q = defect(p)
    assert (hh, zz, jj) == (h, z, j) and 2*q == m+h+2*z
    assert len(a)+len(b) >= m-3*h-2*z-2*empty-j
    robust = len(a)+len(b)
    longer = sum(c.jumps > 0 for c in a+b)
    greatest = max((c.jumps for c in a+b), default=0)
    hits = 0
    for perm, rows, candidates in ((p, g, a), (rg, f, b)):
        central = [c for c in candidates if c.first < c.source <= c.last
                   and all(row != m-1 for row in c.gaps)]
        original = {x for k, row in enumerate(rows) if k % 2 for x in row}
        assert realized(perm, central, original) == len(central)
        # Every constrained interval is a pair of consecutive order coordinates.
        for site in range(n):
            assert sum(c.first <= site <= c.last for c in central) <= 4
        rng.shuffle(central)
        take = (min(9*n-30*q-10*d, 11*n-30*q-20*d))//10
        for count in (max(0, min(take, len(central))), len(central)):
            selected = central[:count]
            used = {j for c in selected for j in c.gaps}
            size = sum(len(rows[j]) for j in used)
            assert size <= d+3*len(selected)+empty
            minimum = (size+1)//2
            if 2*minimum > n-m:
                continue
            quota = rng.randint(minimum, n-m-minimum)
            chosen = assign(rows, selected, quota)
            current = realized(perm, selected, chosen)
            assert current >= len(selected)-4
            hits += current
    return robust, longer, greatest, hits


def nested(gaps):
    sites = []
    n = 0
    for width in gaps:
        sites.append(n)
        n += 1+width
    assert len(sites) % 2 == 0
    order = list(range(n))
    for a, b in zip(sites, reversed(sites)):
        order[a] = b
    return order


def main():
    rng = Random(19421)
    # Consecutive zero gaps in the continuation alternate with positive gaps.
    # Split the nested matching across the cut to exercise both terminal types.
    examples = [nested([1, 0]*k+[1, 2]+[2]*(2*k+2)) for k in range(1, 24)]
    for _ in range(450):
        size = 2*rng.randrange(2, 28)
        examples.append(nested(rng.choices([0, 1, 2, 3, 4], [4, 7, 5, 1, 2], k=size)))
    totals = [0, 0, 0, 0]
    diagrams = 0
    for family in (permutations(range(8)), (generated(rng) for _ in range(1800)), examples):
        for p in family:
            total, extended, jumps, hits = inspect(p, rng)
            diagrams += 1
            totals[0] += total
            totals[1] += extended
            totals[2] = max(totals[2], jumps)
            totals[3] += hits
    print(f'{diagrams} diagrams in both orientations, {totals[0]} eligible comparisons')
    print(f'{totals[1]} extended comparisons, maximum {totals[2]} empty-gap continuations')
    print(f'{totals[3]} comparisons replayed after exact quota assignment')


if __name__ == '__main__':
    main()
