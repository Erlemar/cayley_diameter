"""Bound every remaining two-mark circumference using negative-charge neutral intervals."""
from collections import defaultdict
from functools import cache
from itertools import product

from verify_tight_ring_height_one_two_marks import circle, prior, signed_allowance
from verify_tight_ring_middle_two_marks import eight, first_stage, passes, two
from verify_tight_ring_two_marks_ten import marked
from wrapped4_intervals import check, concatenate
from wrapped4_neighboring_pair_outliers import charts


LIMIT = 120


def neutral_costs():
    tiles = charts()
    options = {j: tiles[6*j, 3*j] for j in range(1, 7)}
    options[14] = concatenate([tiles[42, 15], tiles[42, 27]])
    costs = {}
    for j, chart in options.items():
        check(chart)
        v, q, front, back = chart
        assert q == 3*j and v == tuple(i ^ 1 for i in range(6*j))
        costs[j] = len(front) + len(back) - 3*j*j
    assert tuple(costs.values()) == (1, 0, 1, 0, -1, -2, -6)
    result = [0]
    for length in range(1, LIMIT+1):
        result.append(min(cost+result[length-j] for j, cost in costs.items() if j <= length))
    return result


def line_costs():
    neutral = neutral_costs()
    raw = [neutral]
    bound = [[min(neutral[i], prior.line_charge(0, 0, i%2)) for i in range(LIMIT+1)]]
    for e in range(1, 9):
        row = [None]
        for length in range(1, LIMIT+1):
            # A run of clean triples followed by the first positive-excess triple.
            row.append(max(neutral[z] + prior.triple_charge(v, 0) + raw[e-v][length-z-1]
                           for z in range(length) for v in range(1, e+1)
                           if raw[e-v][length-z-1] is not None))
        raw.append(row)
        bound.append([None] + [min(row[i], prior.line_charge(e, 0, i%2))
                              for i in range(1, LIMIT+1)])
    for e, row in enumerate(raw):
        for i in range(6*e, LIMIT-5):
            assert row[i+6] <= row[i]-2
    return bound


@cache
def marked_charge(b, r, w):
    if r == 0:
        assert w == 0
    widths = [xs for xs in prior.tails(w, 0, r, w+1) if sum(xs) == r+w]
    q, k = 2+r, b+r+w
    data = [marked(b, a, (), xs) for a in range(1, b+1) for xs in widths]
    assert data and all(t[:2] == (q, k) for t in data)
    return q, k, max(t[2] for t in data)


def constants(d):
    result = defaultdict(dict)
    tested = 0
    for b in range(1, d+4):
        for x in range(b, d+5-b):
            total = d+4-b-x
            for r, s in product(range(3), repeat=2):
                for w in range(total+1 if r else 1):
                    for z in range(total-w+1 if s else 1):
                        for e in range(total-w-z+1):
                            f = total-w-z-e
                            for left, right in product((False, True), repeat=2):
                                if (e and not left) or (f and not right):
                                    continue
                                one = (3, 3+e, 0) if left else (0, 0, 0)
                                two = (3, 3+f, 0) if right else (0, 0, 0)
                                cost = circle((marked_charge(b, r, w), one, marked_charge(x, s, z), two))
                                key = e, f, left, right
                                by_residue = result[key]
                                by_residue[r+s] = max(by_residue.get(r+s, -10**6), cost)
                                tested += 1
    return result, tested


def verify(d, lines):
    bounds, tested = constants(d)
    failures = set()
    # Only L mod 2 affects the signed allowance at fixed r+s.
    for (e, f, left, right), residuals in bounds.items():
        for rs, extra in residuals.items():
            limits = [signed_allowance(4+rs+3*p, d, False, False) for p in (0, 1)]
            for a in (range(1, LIMIT+1) if left else (0,)):
                for b in (range(1, LIMIT+1) if right else (0,)):
                    n = 2*(4+rs+3*(a+b))+d
                    excess = extra+3*(lines[e][a]+lines[f][b])
                    if excess > limits[(a+b)%2]:
                        assert max(a, b) <= LIMIT-6
                        failures.add(n)
    last = max(failures)
    print('Difference', d, 'piece allocations', tested, 'line profiles', len(bounds),
          'largest circumference missed by this bound', last,
          'all admissible circumferences from', last+2, flush=True)
    return last


@cache
def prefix_choices(b, a, before, r, observed, weight, head, tail, spare):
    """Keep every possible initial reading of the untransferred outgoing gap."""
    choices = set()
    for xs in prior.tails(weight, 0, observed, weight+1):
        common = min(observed, len(head))
        if xs[:common] != head[:common]:
            continue
        remaining = weight-two.weight(xs)
        overlap = max(0, len(tail)-spare)
        if overlap and xs[-overlap:] != tail[:overlap]:
            continue
        used = two.weight(tail[overlap:])
        if remaining < used or (spare <= len(tail) and remaining != used):
            continue
        prices = []
        for j in range(r, observed+1, 3):
            q, _, charge = marked(b, a, before, xs[:j])
            e = weight-two.weight(xs[:j])
            prices.append((charge+2*((q*e)%3), e))
        choices.add(tuple(prices))
    return choices


def endpoint_bound(d, upper, lines):
    @cache
    def half(b, a, before, length, weight, head, tail):
        if length == 0:
            head = tail = ()
        r = length%3
        observed = min(length, r+3)
        # Only the overlap or equality of the observed ends matters beyond this depth.
        spare = min(length-observed, len(tail)+1)
        choices = prefix_choices(b, a, before, r, observed, weight, head, tail, spare)
        assert choices
        price = max(min(charge+3*lines[e][(length-r)//3-i] for i, (charge, e) in enumerate(row))
                    for row in choices)
        return 2+len(before)+length, b+sum(before)+length+weight, price

    def pieces(row, ends, g, h, target):
        b, a, x, y, _, _, u, v = row
        ah, at, bh, bt = ends
        for i, j in product(range(len(at)+1), range(len(bt)+1)):
            left = at[-i:] if i else ()
            right = bt[-j:] if j else ()
            A = half(b, a, right, g-i, u-two.weight(left), ah, at[:-i] if i else at)
            B = half(x, y, left, h-j, v-two.weight(right), bh, bt[:-j] if j else bt)
            if A[2]+B[2]+prior.error(A[0], B[1])+prior.error(B[0], A[1]) <= target:
                return True
        return False

    def either(row, ends, g, h, target):
        ah, at, bh, bt = ends
        return (pieces(row, ends, g, h, target) or
                pieces(two.reflected_case(row), (bt[::-1], bh[::-1], at[::-1], ah[::-1]), h, g, target))

    @cache
    def second(row, ends):
        return tuple(e for e in eight.refinements(row, ends, eight.second_ends) if not passes(row, e, d))

    def extend(length, weight, head, tail):
        depth = len(head)+1
        if 2*len(head) >= length:
            return [(head, tail)]
        if 2*depth-1 == length:
            middle = 1+weight-two.weight(head+tail)
            assert middle >= 1
            return [(head+(middle,), (middle,)+tail)]
        return [(a, b) for a, b in two.extend(head, tail, weight)
                if 2*depth < length or two.weight(a+b) == weight]

    def certified(row, ends, g, h, target):
        if either(row, ends, g, h, target):
            return True
        for refined in second(row, ends):
            if either(row, refined, g, h, target):
                continue
            ah, at, bh, bt = refined
            for a, b in extend(g, row[6], ah, at):
                for x, y in extend(h, row[7], bh, bt):
                    if not either(row, (a, b, x, y), g, h, target):
                        return False
        return True

    by_length = defaultdict(list)
    for row, ends in first_stage(d):
        by_length[row[4:6]].append((row, ends))
    checked = 0
    for n in range(upper, 20, -2):
        m = (n-d)//2
        target = signed_allowance(m, d, False, False)
        for g in range(m-3):
            h = m-4-g
            residues = tuple(j if j < 6 else 6+j%6 for j in (g, h))
            for row, ends in by_length[residues]:
                checked += 1
                if not certified(row, ends, g, h, target):
                    print('Difference', d, 'last unresolved circumference', n,
                          'tested endpoint descriptions', checked, 'first failed bound', row, ends, g, h, flush=True)
                    half.cache_clear()
                    second.cache_clear()
                    return n
    return 0


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    prior.verify_line_bounds(prior.attach, prior.triple_charge)
    costs = line_costs()
    for difference in (5, 6):
        first = verify(difference, costs)
        assert first == {5: 391, 6: 446}[difference] and first < 6*LIMIT
        assert endpoint_bound(difference, first, costs) == {5: 311, 6: 338}[difference]
