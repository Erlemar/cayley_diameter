"""A pair of noncrossing chords with centered three-divisible charts in its gaps."""

from functools import cache
from itertools import combinations, product

from wrapped4_three_chord_join import missing_crossings, routes, skeleton, target_slots


@cache
def two_chord_plan(core, gaps, excess):
    """Return a packet lift with at most the specified excess in the relabeling."""
    assert len(core) == 4 and excess in (2, 5)
    for count in range(1, min(2, len(gaps))+1):
        for anchors in combinations(gaps, count):
            row, _ = skeleton(core, gaps, anchors, ())
            missing = missing_crossings(row)
            for length in range((missing+2)//3, (missing+excess)//3+1):
                for word in routes(row, length):
                    for flags in product((False, True), repeat=count):
                        after = tuple(d for d, keep in zip(anchors, flags) if keep)
                        _, sources = skeleton(core, gaps, anchors, after)
                        slots = target_slots(row, word, False, sources)
                        if slots is not None:
                            order, targets = slots
                            return (anchors, word, False, sources, order, targets,
                                    3*length-missing)
    return None


@cache
def permanent_two_chord_charge(core, occupied):
    """Unknown gap attachments may be added to any superset of the occupied cuts."""
    present = sum(1 << d for d in occupied)
    for mask in range(32):
        if mask & present != present:
            continue
        gaps = tuple(d for d in range(5) if mask >> d & 1)
        if two_chord_plan(core, gaps, 2) is None:
            return 8
    return 2
