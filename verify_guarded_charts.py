"""Check the guarded-chart bounds, the eight-arrow construction, and the finite intercept."""
from fractions import Fraction
from itertools import permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts


def finite_bound(n, six_marks=False):
    """Maximize over the canonical area deficit, allowing either fixed-quota case."""
    top = n*n//4
    uniform = (16*n+204)//9
    worst = (top+4)//3
    for q in range(uniform+1):
        m = min(2*q, n-1)
        fixed = n-m
        any_width = uniform-q
        regular = any_width
        if fixed >= 4:
            regular = min(regular, (14*n+608+104*m//fixed)//9-q)
        if fixed > 8:
            regular = min(regular, (12*n+568+1636*m//fixed)//9-q,
                          (19*q*fixed+477*fixed+918*m)//(3*fixed))
            if six_marks:
                regular = min(regular, (54*n+2912+8384*m//fixed)//45-q,
                              (31*q*fixed+800*fixed+1550*m)//(5*fixed))
            if 10*m <= 7*fixed:
                regular = min(regular, (236*q+5872+9)//36)
        # A quota below four requires min(b,n-b) <= q+3.
        loss = max(0, n-2*q-6)**2//4
        worst = max(worst, (top+max(regular, any_width-loss))//3)
    return min(worst, (306*top+413*n+16524)//918)


def recut(p, cut):
    n = len(p)
    return [(p[(i+cut) % n]-cut) % n for i in range(n)]


def defect(p):
    inversions = sum(v > w for i, v in enumerate(p) for w in p[i+1:])
    return sum(abs(i-v) for i, v in enumerate(p))-inversions


def crossing(first, second):
    a, b = sorted(first)
    c, d = sorted(second)
    return a < c < b < d or c < a < d < b


def check_crossings():
    charts = 0
    for n in range(2, 8):
        for p in permutations(range(n)):
            q = defect(p)
            for cut in range(n):
                z = recut(p, cut)
                same = sum(crossing((i, a), (j, b)) and (i < a) == (j < b)
                           for i, a in enumerate(z) for j, b in enumerate(z) if i < j)
                assert same <= q == defect(z)
                charts += 1
    return charts


def chart_depths(p, chosen, cut):
    n = len(p)
    z = recut(p, cut)
    selected = {(i-cut) % n for i in chosen}
    requests = [sorted((z[i], i) for i in selected),
                [(i, v) for i, v in enumerate(z) if i not in selected]]
    bands = []
    for group in requests:
        removed = []
        result = []
        for coord, source in group:
            result.append(((coord+cut) % n, (source+cut) % n,
                           source-sum(s < source for s in removed)))
            removed.append(source)
        bands.append(result)
    return bands


def check_local_changes(rng):
    n = rng.randrange(24, 88)
    width = rng.randrange(16, min(n, 32)+1)
    sites = rng.sample(range(width), 16)
    marked = [(sites[2*j], sites[2*j+1]) for j in range(8)]
    # Some sampled arrows may already be fixed.
    marked = [(i, i if rng.randrange(4) == 0 else j) for i, j in marked]
    prescribed = dict(marked)
    free = sorted(set(range(n))-set(prescribed.values()))
    rng.shuffle(free)
    stream = iter(free)
    p = [prescribed[i] if i in prescribed else next(stream) for i in range(n)]
    positive = sum(i < v for i, v in enumerate(p))
    negative = sum(i > v for i, v in enumerate(p))
    b = rng.randrange(positive, n-negative+1)
    z = p[:]
    for i, j in marked:
        assert z[i] == j
        k = z.index(i)
        z[k], z[i] = z[i], z[k]
    starts = set(prescribed)
    order = sorted(starts)+[i for i in range(n) if i not in starts]
    index = {v: i for i, v in enumerate(order)}
    z = [index[z[i]] for i in order]
    assert z[:8] == list(range(8))
    upper = {i for i, v in enumerate(z) if i < v}
    fixed = {i for i, v in enumerate(z) if i == v}
    low = b-len(upper)
    assert len(upper) <= positive and n-len(upper)-len(fixed) <= negative
    run = set(range(4))
    if low >= 4 and (len(fixed)-low < 4 or rng.randrange(2)):
        chosen = upper | run | set(rng.sample(sorted(fixed-run), low-4))
        guarded = 1
    else:
        chosen = upper | set(rng.sample(sorted(fixed-run), low))
        guarded = 0
    original = chart_depths(z, chosen, 0)
    physical = [(v+b) % n for v in z]
    length = sum(outgoing_counts(minimum_lift(physical)))
    for j in range(3):
        shifted = chart_depths(z, chosen, j)
        assert sum(t for band in shifted for _, _, t in band) == length
        expected = [(c, s, t-j) for c, s, t in original[guarded]]
        assert shifted[guarded] == expected and all(t >= 2 for _, _, t in expected)
    return len(original[guarded])


if __name__ == "__main__":
    print("Circular charts checked for the crossing bound:", check_crossings())
    rng = Random(704129)
    guarded = sum(check_local_changes(rng) for _ in range(600))
    print("Local changes checked on 600 permutations; guarded requests:", guarded)
    largest = max((Fraction(54*finite_bound(n)-18*(n*n//4)-23*n, 54), n)
                  for n in range(12, 3000))
    assert largest == (Fraction(928, 27), 698)
    print("Largest finite intercept and its size:", *largest)
    improved = max((Fraction(54*finite_bound(n, True)-18*(n*n//4)-23*n, 54), n)
                   for n in range(12, 3000))
    assert improved == (Fraction(539, 18), 501)
    print("Six-mark finite intercept and its size:", *improved)
    for n in (100, 1000, 3000):
        print("Width-independent upper bound:", n, finite_bound(n, True))
