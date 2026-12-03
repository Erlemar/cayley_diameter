"""Check the cycle-wise area inequality for bounded lifts on literal labels."""

from itertools import permutations
from math import gcd
from random import Random

from wrapped4_bridge import source_from_code
from wrapped4_general import minimum_lift, outgoing_counts


def check(w):
    n = len(w)
    code = outgoing_counts(w)
    M = max(code)
    f = [x + n - M for x in w]
    assert all(i <= v <= i + n for i, v in enumerate(f))
    unseen = set(range(n))
    total = support = 0
    cycles = []
    while unseen:
        start = i = min(unseen)
        cycle = []
        while i in unseen:
            unseen.remove(i)
            cycle.append(i)
            i = f[i] % n
        assert i == start
        motion = sum(f[i] - i for i in cycle)
        assert motion % n == 0
        u = motion // n
        cycles.append((cycle, u))
        charge = M * u - sum(code[i] for i in cycle)
        assert charge >= len(cycle) - 1
        if len(cycle) == 1:
            assert charge == 0
        else:
            assert 1 <= u < len(cycle)
            support += len(cycle)
        total += charge
    assert total == M * (n - M) - sum(code)
    divisor = gcd(*code)
    assert divisor * support <= (divisor + 1) * total
    for C, u in cycles:
        for D, v in cycles:
            lost = sum(f[i] > f[j] + (j <= i)*n for i in C for j in D)
            pair = u*(len(D)-v)-lost
            if C is D:
                assert pair >= len(C)-1
                continue
            other = sum(f[i] > f[j] + (j <= i)*n for i in D for j in C)
            assert pair == v*(len(C)-u)-other
            colors = [color for _, color in sorted([(i, 0) for i in C]+[(j, 1) for j in D])]
            blocks = sum(c != colors[j-1] for j, c in enumerate(colors))//2
            assert pair >= int(blocks > 1)
            if u == v == 1 and min(len(C),len(D)) > 1:
                assert pair == blocks-1
    return total, support


def verify():
    counted = 0
    for n in range(2, 9):
        for p in permutations(range(n)):
            check(minimum_lift(p))
            counted += 1
    rng = Random(78852)
    for _ in range(600):
        n = rng.randint(9, 80)
        check(minimum_lift(rng.sample(range(n), n)))
    examples = 0
    for d in range(1, 9):
        for h in (d, 2 * d, 3 * d):
            M = d + (d + 1) * h
            base = ([0] * h + [h]) * (d + 1)
            for extra in (1, 3, 11):
                code = base.copy()
                for _ in range(extra):
                    code.insert(rng.randrange(len(code) + 1), M)
                assert check(source_from_code(code)) == (d, d + 1)
                examples += 1
    print(f"Verified {counted} finite permutations, 600 larger lifts, "
          f"and {examples} sharp examples.")


if __name__ == "__main__":
    verify()
