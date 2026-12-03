"""Construct a sharp word for arbitrary reordered cyclic intervals of width >= 3."""
from collections import defaultdict
from itertools import permutations, product
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_rotation_words import rotation_word
from wrapped4_runs import gather, rectangle
from wrapped4_single_site import turn


def fixed_allocation(fixed, quota):
    """Assign complete fixed intervals except for at most one longest donor."""
    donor = max(fixed, key=lambda p: p[1])
    pieces = []
    for start, width in fixed:
        if start == donor[0]:
            continue
        selected = quota > donor[1]
        pieces.append((start, width, selected))
        if selected:
            quota -= width
    start, width = donor
    if quota in (0, width):
        pieces.append((start, width, bool(quota)))
        return pieces, start+width
    # Put the shorter part immediately before the cut. It is the only
    # possible singleton and will end both of the linear lists.
    first, flag = (quota, True) if quota <= width-quota else (width-quota, False)
    pieces.extend(((start, first, flag), (start+first, width-first, not flag)))
    return pieces, start+first


def half_allocation(fixed):
    """Split each fixed run into triples and an even remainder of size two or four."""
    groups = defaultdict(list)
    for start, width in fixed:
        residual = (0, 4, 2)[width % 3]
        if residual:
            groups[residual].append(start)
        groups[3].extend(range(start+residual, start+width, 3))
    threes, twos, fours = groups[3], groups[2], groups[4]
    assert len(threes) % 2 == 0
    pieces = []
    seam = fixed[0][0]
    if len(twos) % 2 == 0:
        for i, s in enumerate(twos):
            pieces.append((s, 2, i < len(twos)//2))
        if len(fours) % 2:
            s = fours.pop()
            pieces.extend(((s, 2, True), (s+2, 2, False)))
            seam = s+2
        for i, s in enumerate(fours):
            pieces.append((s, 4, i < len(fours)//2))
        for i, s in enumerate(threes):
            pieces.append((s, 3, i < len(threes)//2))
    else:
        units = len(twos)+2*len(fours)
        if units == 1:
            s = twos[0]
            # The two and its first adjacent triple belong to the same run.
            threes.remove(s+2)
            pieces.extend(((s, 1, True), (s+1, 4, False)))
            seam = s+1
            for i, start in enumerate(threes):
                pieces.append((start, 3, i < (len(threes)+1)//2))
        else:
            left = (units-3)//2
            nf = min(left//2, len(fours))
            nt = left-2*nf
            assert 0 <= nt <= len(twos)
            for i, s in enumerate(twos):
                pieces.append((s, 2, i < nt))
            for i, s in enumerate(fours):
                pieces.append((s, 4, i < nf))
            for i, s in enumerate(threes):
                pieces.append((s, 3, i <= len(threes)//2))
    assert sum(w*(1 if sel else -1) for _, w, sel in pieces) == 0
    return pieces, seam


def run_plan(x, b, base, moved, pieces, cut):
    n = len(x)
    lengths, lower, upper = {}, [], []
    intervals = list((s, w, flag) for s, w, flag in pieces)
    intervals.extend((s, w, None) for s, w in moved)
    for s, w, flag in sorted(intervals, key=lambda t: (t[0]-cut) % n):
        pos = (s-cut) % n
        value = (x[(base+s) % n]-base-cut-b) % n
        assert max(pos, value)+w <= n
        if flag is None:
            flag = value > pos
        else:
            assert value == pos
        lengths[value] = w
        (lower if flag else upper).append(value)
    assert sum(lengths[k] for k in lower) == b
    return ((base+cut) % n, gather(list(lengths), sorted(lower), lengths),
            gather(sorted(lengths), upper, lengths))


def excess(a, c):
    if max(a, c) < 3 and min(a, c) == 1:
        raise AssertionError("Unexpected short singleton rectangle")
    return 2*(a*c % 3) + 6*(min(a, c) == 1 and (a*c) % 3 != 0)


def sorting_word(x, audit=False):
    n = len(x)
    if n < 12 or sorted(x) != list(range(n)):
        raise ValueError("Expected a permutation on at least twelve sites.")
    lift = minimum_lift(x)
    b = max(v-i for i, v in enumerate(lift))
    d = [(v-i) % n for i, v in enumerate(x)]
    starts = [i for i in range(n) if d[i] != d[i-1]]
    if not starts:
        return rotation_word(n, b)
    base = next(i for i in starts if d[i-1] == b)
    starts = sorted((i-base) % n for i in starts)
    fixed, moved = [], []
    quota = b
    for s, end in zip(starts, starts[1:]+[n]):
        w = end-s
        if w < 3:
            raise ValueError("A maximal run has fewer than three sites.")
        v = (x[(base+s) % n]-base-b) % n
        if v == s:
            fixed.append((s, w))
        else:
            moved.append((s, w))
            quota -= w*(v > s)
    choices = [fixed_allocation(fixed, quota)]
    if 2*quota == sum(w for _, w in fixed):
        choices.append(half_allocation(fixed))
    best, result = None, None
    for pieces, cut in choices:
        seam, front, back = run_plan(x, b, base, moved, pieces, cut)
        area = sum(a*c for _, a, c in front+back)
        size = (area+sum(excess(a,c) for _,a,c in front+back))//3
        if audit:
            assert area == sum(outgoing_counts(lift))
        if best is None or size < best:
            best, result = size, (seam, front, back)
    seam, front, back = result
    first = [v for start,a,c in front for v in rectangle(a,c,start)]
    last = [v for start,a,c in back for v in rectangle(a,c,start)]
    path = list(shifted(first, seam, n))+list(shifted(undo(last), seam+b, n))
    assert len(path) == best <= (n*n//4+4)//3
    return path


def permuted(widths, p, offset):
    blocks, s = [], 0
    for w in widths:
        blocks.append(range(s, s+w))
        s += w
    return [(v+offset) % s for k in p for v in blocks[k]]


def verify():
    cases = 0
    def replay(x):
        nonlocal cases
        word = sorting_word(x, audit=True)
        for v in word:
            turn(x, abs(v)-1, 4, 1 if v>0 else -1)
        assert x == list(range(len(x)))
        cases += 1
    for widths in product((3,4,5), repeat=4):
        for p in permutations(range(1,4)):
            for offset in range(sum(widths)):
                replay(permuted(widths, (0,)+p, offset))
    rng = Random(438297)
    for _ in range(750):
        k = rng.randrange(4,20)
        widths = rng.choices((3,3,3,4,4,5,6,7,8,9,10,13), k=k)
        replay(permuted(widths, rng.sample(range(k),k), rng.randrange(sum(widths))))
    # Include two moving triples separated by arbitrary fixed runs, and
    # multiple four-site transpositions nested around the two triple gaps.
    for a,b in product(range(3,19), repeat=2):
        for more in (False, True):
            widths, p = (3,a,3,b), (2,1,0,3)
            if more:
                widths, p = (4,4)+widths+(4,7), (6,1,4,3,2,5,0,7)
            for offset in (sum(widths)//2-1, sum(widths)//2, sum(widths)//2+1):
                replay(permuted(widths, p, offset))
    print(f"Replayed {cases} unequal-block words and independently checked their adjacent areas.")


if __name__ == "__main__":
    verify()
