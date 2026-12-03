"""Construct wrapped four-turn words with arbitrary marked labels among neighboring pairs.

The circle starts at a marked site. gaps[i] counts the even number of sites
after mark i, paired consecutively. order[i] is the destination mark rank.
"""
from functools import cache
from itertools import accumulate
from random import Random

from verify_mixed_short_reversals import restore_adjacent
from verify_reversal_outliers import grouped_gathering
from wrapped4_general import shifted, undo
from wrapped4_intervals import check, concatenate
from wrapped4_rotation_words import rotation_word


def tile(n, quota, front, back):
    return tuple(i ^ 1 for i in range(n)), quota, front, back


def complementary(chart):
    u, e, front, back = chart
    return u, len(u)-e, undo(back), undo(front)


@cache
def charts():
    six = tile(6, 3, (), (2, -1, -3, -2))
    twelve = tile(12, 6, (2, -5, -6), (6, -3, 6, 9, 8, -4, 6, 5, 2))
    fourteen = tile(14, 5, (-2, -4, -6, -10, -7, 5, 3),
                    (9, 7, -5, -2, -6, -8, -10))
    sixteen = tile(16, 6, (-2, -10, -4, -6, -7, 5, -12, 3, -9, -6),
                   (-9, -10, 12, -9, 7, -5, -2, -6, -8, -10))
    twentytwo = tile(22, 9, (-4, -6, -8, -12, -14, -9, 7, -11, -16, 5,
                             -13, -8, -18, -15, -10, 2, -12, 5, -7, -9),
                     (-11, 14, 12, 17, 12, -8, 15, 14, 11, 9, -18, -5,
                      -2, -7, -8, -10, -12, -4))
    nines = complementary(fourteen)
    low = concatenate([fourteen]*3)
    high = complementary(low)
    table = {
        (6, 3): six, (12, 6): twelve, (18, 9): concatenate([six, twelve]),
        (24, 12): concatenate([twelve]*2),
        (30, 15): concatenate([nines, sixteen]),
        (36, 18): concatenate([nines, twentytwo]), (42, 15): low, (42, 27): high,
    }
    for chart in [fourteen, sixteen, twentytwo, *table.values()]:
        check(chart)
    return table


# These words restore every borrowed label at the end of the operation.
PAIR_CLEAR = ((), (1, 3, 2, 3, 3), (2, 3, -1, -3), (1, 2, 3, 3, -2),
              (1, 2, 4, 3, 5, -2), (2, 2, -1, 4, -7, 6, 6),
              (2, 2, -1, 4, 6, -9, 8, 8))


def mark_sites(gaps):
    return list(accumulate((1+g for g in gaps[:-1]), initial=0))


def physical(gaps, order, b):
    n = len(order)+sum(gaps)
    marks = mark_sites(gaps)
    source = list(range(n))
    for i, (at, length) in enumerate(zip(marks, gaps)):
        source[at] = marks[order[i]]
        for j in range(at+1, at+length+1, 2):
            source[j], source[j+1] = j+1, j
    return [(x+b) % n for x in source]


def middle(gaps, order, b, allocation, lower_fixed):
    n = len(order)+sum(gaps)
    marks = mark_sites(gaps)
    front, back, clearing, restored = [], [], [], []
    objects, lower, groups = [], set(), []
    fixed_index = 0
    for i, (mark, (bins, extra_fixed, tail)) in enumerate(zip(marks, allocation)):
        item = (marks[order[i]],)
        objects.append(item)
        groups.append([item])
        if order[i] > i:
            lower.add(item)
        at = mark+1
        for width, quota in bins:
            _, _, p, q = charts()[width, quota]
            front.extend(shifted(p, at, n))
            back.extend(shifted(q, at+b, n))
            for j in range(0, width, 3):
                first = at+(j-quota) % width
                packet = (first, first+1, first+2)
                objects.append(packet)
                if j < quota:
                    lower.add(packet)
            at += width
        if extra_fixed:
            clearing.extend(shifted(PAIR_CLEAR[6], at, n))
        if tail == 4:
            clearing.extend(shifted(PAIR_CLEAR[2], at+extra_fixed, n))
        if tail == 2:
            restored.append(at+extra_fixed)
        for j in range(extra_fixed+tail):
            item = (at+j,)
            objects.append(item)
            if j == 0 or fixed_index == lower_fixed:
                groups.append([])
            groups[-1].append(item)
            if fixed_index < lower_fixed:
                lower.add(item)
            fixed_index += 1
        assert at+extra_fixed+tail == mark+1+gaps[i]
    assert sum(map(len, lower)) == b
    upper = [item for item in objects if item not in lower]
    p = grouped_gathering(objects, sorted(lower), groups, n)
    q = grouped_gathering(sorted(objects), upper, groups, n)
    word = front+p+list(shifted(undo(q), b, n))+back
    for at in restored:
        word = restore_adjacent(n, at, word)
    return clearing+word


def central_word(gaps, order, b):
    """Return a word if the two available quotas on each 42-site bin cover b."""
    n = len(order)+sum(gaps)
    counts = [length//42 for length in gaps]
    tails = [length % 6 for length in gaps]
    if b == 0 or not sum(counts):
        return None
    reserved = None
    if sum(tails) < 12:
        reserved = next(i for i, count in enumerate(counts) if count)
        counts[reserved] -= 1
    fixed = sum(tails)+(12 if reserved is not None else 0)
    p = sum(v > i for i, v in enumerate(order))
    base = p+(n-len(order)-fixed)//2-6*sum(counts)
    high = max(0, (b-base-fixed+11)//12)
    lower_fixed = b-base-12*high
    if high > sum(counts) or not 0 <= lower_fixed <= fixed:
        return None
    allocation = []
    for i, count in enumerate(counts):
        take = min(count, high)
        high -= take
        bins = [(42, 27)]*take+[(42, 15)]*(count-take)
        width = gaps[i] % 42-tails[i]
        if width:
            bins.append((width, width//2))
        if i == reserved:
            bins.append((30, 15))
        allocation.append((bins, 12 if i == reserved else 0, tails[i]))
    return middle(gaps, order, b, allocation, lower_fixed)


def transpose(n, i, j):
    if (j-i) % n > n//2:
        i, j = j, i
    distance = (j-i) % n
    prefix = []
    while distance > 3:
        prefix.append(i+1)
        i = (i+3) % n
        distance -= 3
    local = (PAIR_CLEAR[1], (1, 2, 3, -1, -3), (1, 2, 1, 2, 2))
    return prefix+list(shifted(local[distance-1], i, n))+undo(prefix)


def exterior_word(gaps, order, b):
    n = len(order)+sum(gaps)
    marks = mark_sites(gaps)
    word = []
    for at, length in zip(marks, gaps):
        full, remainder = divmod(length//2, 6)
        for j in range(full):
            word.extend(shifted(PAIR_CLEAR[6], at+1+12*j, n))
        word.extend(shifted(PAIR_CLEAR[remainder], at+1+12*full, n))
    residual = list(order)
    for i in range(len(order)):
        while residual[i] != i:
            j = residual[i]
            word.extend(transpose(n, marks[i], marks[j]))
            residual[i], residual[j] = residual[j], residual[i]
    if b:
        word.extend(rotation_word(n, b))
    return word


def sorting_word(gaps, order, b):
    if not order or len(order) != len(gaps) or sorted(order) != list(range(len(order))):
        raise ValueError("Supply one gap per marked label and a permutation of the marks.")
    if any(g < 0 or g % 2 for g in gaps) or len(order)+sum(gaps) < 12:
        raise ValueError("Every gap must contain complete pairs and the host needs twelve sites.")
    n = len(order)+sum(gaps)
    b %= n
    central = central_word(gaps, order, b)
    return central if central is not None else exterior_word(gaps, order, b)


def verify():
    from wrapped4_bridge import apply_affine
    local = charts()
    center_charges = [0]
    for width in range(6, 42, 6):
        _, e, p, q = local[width, width//2]
        center_charges.append(3*(len(p)+len(q))-e*(width-e))
    assert center_charges == [0, 3, 0, 3, 0, -3, -6]
    for e in (15, 27):
        _, _, p, q = local[42, e]
        assert 3*(len(p)+len(q))-e*(42-e) == -9
    costs = []
    for r in range(0, 42, 2):
        f = r % 6
        costs.append(3*(r+1)+14*(14+center_charges[r//6]+{0: 0, 2: 19, 4: 20}[f]))
    assert max(costs) == 587
    rng = Random(442)
    central = exterior = turns = 0
    for case in range(180):
        m = rng.randrange(1, 9)
        gaps = [2*rng.randrange(0, 24) for _ in range(m)]
        gaps[rng.randrange(m)] += 42
        if case % 3 == 0:
            gaps = [g-g % 6 for g in gaps]
        n = m+sum(gaps)
        order = list(range(m))
        rng.shuffle(order)
        b = (n//2+rng.randrange(-15, 16)) % n if case % 4 else rng.randrange(n)
        word = central_word(gaps, order, b)
        if word is None:
            word = exterior_word(gaps, order, b)
            exterior += 1
            assert 3*len(word) <= b*(n-b)+(m+1)*n+22*m+1
        else:
            central += 1
            defect = sum(abs(v-i) for i,v in enumerate(order))
            defect -= sum(v>w for i,v in enumerate(order) for w in order[i+1:])
            assert 42*len(word) <= 14*(b*(n-b)-defect+60)-3*n+587*m
        out = apply_affine(physical(gaps, order, b), word)
        assert all(v % n == i for i, v in enumerate(out))
        turns += len(word)
    print('Verified the centered charges, both 42-site words and all 21 gap residues.')
    print(central, 'central and', exterior, 'exterior labeled replays;', turns, 'four-turns.')


if __name__ == '__main__':
    verify()
