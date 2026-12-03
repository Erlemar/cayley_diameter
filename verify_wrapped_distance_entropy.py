"""Exact transfer bounds for the linear-width adjacent-distance band and four-turn exceptions."""
from fractions import Fraction
from itertools import permutations, product
from math import factorial

from verify_guarded_charts import chart_depths, defect
from wrapped4_layers import packed_offset_layers


def transfer_bound():
    # F, U, D, C, S denote fixed, double opening, rank-zero double
    # closure, other double closure, and either single closure.
    t = Fraction(2113, 2500)
    x = t**3
    opened = x/(1-x*x)
    direct = x*(1-x*x)
    weights = {'F': 1, 'U': opened, 'D': direct, 'C': opened-direct, 'S': 2*x*x/(1-x*x)}
    patterns = {'FF': 2, 'FUD': 1, 'UDF': 1, 'FUUUF': 1}
    patterns.update({'F'+''.join(row)+'F': 1 for row in product('DC', repeat=3)})
    states = sorted({word[:i] for word in patterns for i in range(len(word))})
    potential = [1000000, 928792, 997930, 991346, 963813, 963813, 991346, 963813,
                 963813, 997930, 991346, 963813, 963813, 991346, 963813, 963813,
                 980029, 987852, 960319, 996506, 963813]
    assert len(potential) == len(states)
    field = dict(zip(states, potential))
    ratios = []
    for s in states:
        total = 0
        for letter, w in weights.items():
            word = s+letter
            price = sum(b for pattern, b in patterns.items() if word.endswith(pattern))
            state = max((v for v in states if word.endswith(v)), key=len)
            total += w*t**price*field[state]
        ratios.append(total/(field[s]*t**6))
    maximum = max(ratios)
    assert maximum < Fraction(10899, 1000)
    return float(maximum)


def signatures(p):
    n = len(p)
    inverse = [0]*n
    for i, j in enumerate(p):
        inverse[j] = i
    active = [[], []]
    word = []
    price = 0
    for i, (v, u) in enumerate(zip(p, inverse)):
        if i == v:
            word.append('F')
            continue
        # At an upper positive endpoint close the earlier source u.
        # At a lower negative endpoint close the earlier target v.
        digits = []
        for stack, endpoint in zip(active, [u, v]):
            if endpoint < i:
                k = stack.index(endpoint)
                digits.append(len(stack)-1-k)
                stack.pop(k)
        price += bool(digits)+sum(digits)
        if not digits:
            word.append('U')
        elif len(digits) == 1:
            word.append('S')
        else:
            word.append('C' if any(digits) else 'D')
        if v > i:
            active[0].append(i)
        if u > i:
            active[1].append(i)
    assert active == [[], []] and price == defect(p)
    return ''.join(word)


def physical_patterns():
    checked = hits = 0
    for p in permutations(range(8)):
        fixed = [i for i, j in enumerate(p) if i == j]
        chosen = set(fixed[:len(fixed)//2])
        chosen.update(i for i, j in enumerate(p) if i < j)
        word = signatures(p)
        realized = set()
        for band in chart_depths(p, chosen, 0):
            for (_, i, a), (end, j, b) in zip(band, band[1:]):
                if i < j and (a-b) % 3 == 0:
                    realized.add((i, j, end))
        for i in range(len(p)):
            if word[i:i+3] == 'FUD':
                assert (i, i+1, i+2) in realized
                hits += 1
            if word[i:i+5] == 'FUUUF' and ((i in chosen) == (i+4 in chosen)):
                assert (i, i+4, i+4) in realized
                hits += 1
        checked += 1
    assert checked == factorial(8)
    print(f'{checked} arc words reconstructed, {hits} local comparisons checked')


def small_bands():
    # Independent annotation counts from the exact canonical offset formula.
    for n in range(2, 9):
        observed = {}
        for p in permutations(range(n)):
            positive = sum(i < j for i, j in enumerate(p))
            negative = sum(i > j for i, j in enumerate(p))
            q = defect(p)
            for b in range(positive, n-negative):
                observed[b, q] = observed.get((b, q), 0)+1
        total = 0
        for b, _, counts in packed_offset_layers(n, n*n//4):
            for q, value in enumerate(counts):
                assert observed.get((b, q), 0) == value
                total += value
        assert total == factorial(n)


if __name__ == '__main__':
    print(f'Largest transfer row ratio is {transfer_bound():.9f}.')
    physical_patterns()
    small_bands()
