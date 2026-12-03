"""Frozen mathematical helper functions, copied verbatim from reviewed sources.

Origin and exact hashes are recorded in frozen_routing_manifest.json.
This module contains no CLI operations.
"""

from collections import Counter


def budget_plan(col, terminals, start=0, weights=None):
    """weights (optional dict class -> integer >= 0) replaces the 0/1 terminal indicator; lone = component
    weight exactly 1 (e.g. K1 classes 1, K2 classes 2, compatible classes 0)."""
    m = len(col)
    order = [(start + t) % m for t in range(m)]
    parent = {c: c for c in set(col)}

    def find(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    rem = Counter(col)  # remaining (unscanned) points per merged class, keyed by root
    assert min(rem.values()) >= 2, "every class needs >= 2 points"
    if weights is None:
        wt = {c: int(c in terminals) for c in parent}
    else:
        wt = {c: int(weights.get(c, 0)) for c in parent}
        assert min(wt.values()) >= 0
    blocks = []
    lone_final = 0

    def merge(a, b):
        parent[a] = b
        rem[b] += rem[a]
        wt[b] += wt[a]
        rem[a] = 0
        return b

    def finalize_check(r):
        # a merged class with no remaining point is a finished component; only the last step may leave it lone
        assert rem[r] == 0
        return int(wt[r] == 1)

    pos = 0
    while pos < m:
        p0 = order[pos]
        x = find(col[p0])
        if (
            pos + 1 == m
        ):  # base: one point left, its class has exactly this point and weight >= 1
            assert rem[x] == 1 and wt[x] >= 1
            rem[x] = 0
            lone_final += finalize_check(x)
            pos += 1
            continue
        p1 = order[pos + 1]
        y = find(col[p1])
        if x != y:  # case 1: block (q1, q2)
            blocks.append(p0)
            rem[x] -= 1
            rem[y] -= 1
            r = merge(x, y)
            if rem[r] == 0:
                assert wt[r] >= 2
            pos += 2
        elif rem[x] >= 3:  # case 2a: q1 can never be used
            rem[x] -= 1
            pos += 1
        elif wt[x] != 1:  # case 2b: local pair of weight != 1, isolated, not lone
            assert rem[x] == 2
            rem[x] = 0
            lone_final += finalize_check(x)
            pos += 2
        elif pos + 2 == m:  # case 2c base: the last two points form a weight-1 class
            rem[x] = 0
            lone_final += finalize_check(x)
            pos += 2
        else:  # case 2c: block (q2, q3), q1 dropped
            p2 = order[pos + 2]
            y2 = find(col[p2])
            assert y2 != x
            blocks.append(p1)
            rem[x] = 0
            rem[y2] -= 1
            r = merge(x, y2)
            if rem[r] == 0:
                assert wt[r] >= 2
            pos += 3
        # invariant F on every live merged class
        for c in (x, y):
            r = find(c)
            if rem[r] == 1:
                assert wt[r] >= 1
    assert lone_final <= 1
    return blocks


def _weights(col, terminals, weights):
    if weights is None:
        return {c: int(c in terminals) for c in set(col)}
    return {c: int(weights.get(c, 0)) for c in set(col)}


def check_plan(col, blocks, terminals, weights=None):
    """Independent check; returns the number of lone components (total weight exactly 1; with 0/1 weights:
    exactly one terminal)."""
    m = len(col)
    used = set()
    parent = {c: c for c in set(col)}

    def find(c):
        while parent[c] != c:
            c = parent[c]
        return c

    for i in blocks:
        j = (i + 1) % m
        assert i not in used and j not in used, "blocks share a point"
        used.add(i)
        used.add(j)
        assert col[i] != col[j], "monochromatic block"
        a, b = find(col[i]), find(col[j])
        assert a != b, "color graph has a cycle or a parallel edge"
        parent[a] = b
    w = _weights(col, terminals, weights)
    tot = Counter()
    for c in parent:
        tot[find(c)] += w[c]
    return sum(1 for v in tot.values() if v == 1)
