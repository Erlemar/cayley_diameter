"""Gather maximal common intervals in two linear charts of a circular permutation.

Each entry in the plan is a stable exchange of two adjacent intervals; every
such exchange is expanded into signed nonwrapping four-window moves.
"""
from itertools import permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_rotation_words import BASE, rotation_word
from wrapped4_shuffles import emit_local
from wrapped4_single_site import turn


def rectangle(left, right, start):
    """Linear word carrying [upper block, lower block] to [lower, upper]."""
    if min(left, right) == 1 and max(left, right) <= 2:
        w = []
        emit_local(w, start, "1"*left + "0"*right)
        return w
    if right % 3 == 0:
        return [start+i for z in range(0, right, 3) for i in range(z+left, z, -1)]
    if left % 3 == 0 or left < right:
        return undo(rectangle(right, left, start))
    if right == 1:
        v = 3 + left % 3
        w = [-(start+j-2) for j in range(left, v, -3)]
        base = (2, 1, 2, 1) if v == 4 else (1, 1, -3, 2, 1)
        return w + [(1 if k > 0 else -1)*(start+abs(k)) for k in base]
    a = 2 if right == 2 else 3 + right % 3
    c = 2 if left == 2 else 3 + left % 3
    w = [start+i for z in range(0, right-a, 3) for i in range(z+left, z, -1)]
    at = start+right-a
    for width in range(left, c, -3):
        w.extend(-(at+width-2+j) for j in range(a))
    base = (1, 1) if a == c == 2 else BASE[a, c]
    return w + [(1 if k > 0 else -1)*(at+abs(k)) for k in base]


def gather(order, wanted, lengths):
    """List stable block exchanges gathering wanted at the head, in order."""
    current, start = list(order), 0
    result = []
    for first in wanted:
        j = current.index(first)
        previous = sum(lengths[v] for v in current[:j])
        if previous:
            result.append((start, previous, lengths[first]))
        current.pop(j)
        start += lengths[first]
    return result


def plan(x):
    n = len(x)
    if n < 12 or sorted(x) != list(range(n)):
        raise ValueError("Expected at least twelve labeled sites.")
    residues = [(v-i) % n for i, v in enumerate(x)]
    lift = minimum_lift(x)
    b = max(v-i for i, v in enumerate(lift))
    breaks = [i for i in range(n) if residues[i] != residues[i-1]]
    if not breaks:
        return b, 0, 0, b*(n-b), [], []
    seam = next(i for i in breaks if residues[i-1] == b)
    sigma = [(x[(seam+i) % n] - seam-b) % n for i in range(n)]
    fixed = [i for i in range(n) if sigma[i] == i]
    ties = b-sum(sigma[i]>i for i in range(n))
    assert 0 <= ties <= len(fixed)
    tied = set(fixed[:ties])
    if 0 < ties < len(fixed) and fixed[ties-1]+1 == fixed[ties]:
        cut = fixed[ties]
        a, z = cut-1, cut+1
        while a and sigma[a-1] == a-1:
            a -= 1
        while z < n and sigma[z] == z:
            z += 1
        if cut-a == 1 or z-cut == 1:
            # End both linear charts at the singleton. The number of positive
            # displacements is invariant under a simultaneous change of origin.
            if cut-a == 1:
                tied.remove(a)
                tied.add(z-1)
            seam = (seam+z) % n
            tied = {(i-z) % n for i in tied}
            sigma = [(x[(seam+i) % n]-seam-b) % n for i in range(n)]
    selected = tied.union(i for i in range(n) if sigma[i]>i)
    assert len(selected) == b
    lengths, lower, upper = {}, [], []
    j = 0
    while j < n:
        end = j+1
        while end < n and sigma[end] == sigma[end-1]+1 and (end in selected) == (j in selected):
            end += 1
        lengths[sigma[j]] = end-j
        (lower if j in selected else upper).append(sigma[j])
        j = end
    front = gather(list(lengths), sorted(lower), lengths)
    back = gather(sorted(lengths), upper, lengths)
    area = sum(a*c for _, a, c in front+back)
    assert len(front)+len(back) < len(breaks)
    return b, seam, len(breaks), area, front, back


def sorting_word(x):
    b, seam, runs, area, front, back = plan(x)
    if not runs:
        return rotation_word(len(x), b), area
    first = [m for start, a, c in front for m in rectangle(a, c, start)]
    last = [m for start, a, c in back for m in rectangle(a, c, start)]
    path = list(shifted(first, seam, len(x))) + list(shifted(undo(last), seam+b, len(x)))
    return path, area


def inflate(p, k, shift):
    return [(k*v+j+shift) % (k*len(p)) for v in p for j in range(k)]


def check_long_runs(x, area):
    b, seam, runs, _, _, _ = plan(x)
    if not runs:
        return
    n = len(x)
    d = [(x[(seam+i) % n]-seam-b) % n - i for i in range(n)]
    starts = [i for i in range(n) if d[i] != d[i-1]]
    assert len(starts) == runs and all((j-i) % n >= 4 for i,j in zip(starts, starts[1:]+starts[:1]))
    fast = sum(abs(d[i]) >= 4 for i in starts)
    fixed = sum(d[i] == 0 for i in starts)
    support = sum(v != 0 for v in d)
    q = b*(n-b)-area
    assert runs-fast+fixed <= 2*fast
    assert 2*q >= 12*fast+support >= 8*runs


def verify():
    rng = Random(175267)
    examples = 0
    for n in range(12, 47):
        for _ in range(12):
            x = list(range(n))
            rng.shuffle(x)
            word, area = sorting_word(x)
            runs = sum(x[i] != (x[i-1]+1) % n for i in range(n))
            assert area == sum(outgoing_counts(minimum_lift(x))) and 3*len(word) <= area+14*(runs-1)
            for v in word:
                turn(x, abs(v)-1, 4, 1 if v > 0 else -1)
            assert x == list(range(n))
            examples += 1
    block_cases = 0
    for size in range(3, 12):
        orders = (list(permutations(range(size))) if size <= 5 else
                  [rng.sample(range(size), size) for _ in range(18)])
        for p in orders:
            for k in (3, 4, 5, 6, 7):
                if size*k < 12:
                    continue
                for offset in range(k):
                    n = size*k
                    x = inflate(p, k, offset)
                    word, area = sorting_word(x)
                    b, _, runs, _, front, back = plan(x)
                    if runs:
                        inv = sum(outgoing_counts(minimum_lift(x)))
                        assert area == inv
                        q = b*(n-b)-area
                        assert q % (k*k) == 0
                        coarse_q = q // (k*k)
                        assert sum(min(a,c) == 1 for _,a,c in front+back) <= 1
                        assert 3*len(word)-area <= (14 if k % 3 == 0 else 16*coarse_q+2)
                    assert len(word) <= (n*n//4+4)//3
                    for v in word:
                        turn(x, abs(v)-1, 4, 1 if v > 0 else -1)
                    assert x == list(range(n))
                    block_cases += 1
    unequal = 0
    for size in range(3, 13):
        for trial in range(15):
            minimum = 4 if trial % 2 else 3
            widths = [rng.randint(minimum, minimum+8) for _ in range(size)]
            n = sum(widths)
            blocks, start = [], 0
            for width in widths:
                blocks.append(range(start, start+width))
                start += width
            rng.shuffle(blocks)
            offset = rng.randrange(n)
            x = [(v+offset) % n for block in blocks for v in block]
            word, area = sorting_word(x)
            runs = sum(x[i] != (x[i-1]+1) % n for i in range(n))
            if runs:
                assert 3*len(word) <= area+4*runs+2
                if minimum == 4:
                    check_long_runs(x, area)
                    assert len(word) <= (n*n//4+4)//3
            for v in word:
                turn(x, abs(v)-1, 4, 1 if v > 0 else -1)
            assert x == list(range(n))
            unequal += 1
    print(f"Replayed {examples} arbitrary inputs, {block_cases} equal-block cases and {unequal} unequal-block cases.")


if __name__ == "__main__":
    verify()
