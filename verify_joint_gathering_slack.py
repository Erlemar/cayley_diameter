"""Exact arithmetic for the two-orientation upper bound on the unrestricted diameter."""

from fractions import Fraction as Q
from itertools import product


def verify_run_ends():
    cases = 0
    for length in range(4, 16):
        for middle in product((0, 1), repeat=length-1):
            for bits in ((0,)+middle, middle+(0,)):
                fixed = [i for i, v in enumerate(bits) if v]
                count = len(fixed)
                keep = count-count%3
                if not keep:
                    continue
                active = bits[fixed[0]:fixed[keep-1]+1].count(0)
                tail = fixed[keep:]
                preserved = sum(b == a+1 for a, b in zip(tail, tail[1:]))
                unused = bits.count(0)-active
                assert unused+preserved >= 1+max(0, len(tail)-1)
                price = (36, 38, 37)[active % 3]
                assert 2*len(tail)+price+18-unused-preserved <= 58
                cases += 1
    return cases


def verify():
    # Coordinates are the two width errors, surplus long gaps, crossings, missed stops,
    # empty-gap incidences, hidden transpositions, third-type movers, runs, exposed
    # reciprocal pairs and hidden three-site reversals. All are nonnegative.
    names = "minus plus Y z V I E0 h R E A".split()

    def row(**values):
        return [Q(values.get(k, 0)) for k in names]

    ledger = row(minus=1, plus=1, Y=1, z=4, V=1, I=1, E0=2)
    opportunities = row(h=2, minus=2, plus=2, Y=-2, z=8, V=1, E0=4)
    rewards = [a+b for a, b in zip(ledger, row(E=1, A=Q(1, 3), minus=-2))]
    runs = row(R=Q(1, 2), h=-2, z=-1, Y=-1, E0=-1, E=-1, A=-1)
    objective = row(minus=Q(1, 6), plus=-Q(1, 6), Y=Q(1, 3),
                    h=-Q(1, 3), z=-1, R=Q(31, 3))
    weights = [Q(127, 12), Q(619, 24), Q(62), Q(62, 3)]
    rows = [ledger, opportunities, rewards, runs]
    combination = [sum(w*a for w, a in zip(weights, entries)) for entries in zip(*rows)]
    assert all(a >= b for a, b in zip(combination, objective))
    assert 1+sum(w*v for w, v in zip(weights, [6, 12, 6, 0])) == 746
    # A feasible equality case for the numerical inequalities, in units of epsilon.
    point = row(minus=6, R=72, A=36)
    assert [sum(a*b for a, b in zip(r, point)) for r in rows] == [6, 12, 6, 0]
    assert 1+sum(a*b for a, b in zip(objective, point)) == 746
    assert 3*15*746 == 33570
    # Row zero of (182) bounds the internal stable binary sort at every number of openings.
    assert max((36, 38, 37))+3*6+2+2*2 == 62
    c = Q(29, 3)
    objective[names.index('R')] = c
    weights = [c+Q(1, 4), 5*c/2-Q(1, 24), 6*c, 2*c]
    combination = [sum(w*a for w, a in zip(weights, entries)) for entries in zip(*rows)]
    assert all(a >= b for a, b in zip(combination, objective))
    assert 1+sum(w*v for w, v in zip(weights, [6, 12, 6, 0])) == 698
    assert 1+sum(a*b for a, b in zip(objective, point)) == 698
    assert 3*15*698 == 31410
    print("Both rational certificates verified. Denominators 33,570 and 31,410.")
    print(verify_run_ends(), "oriented run endpoint counts checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
