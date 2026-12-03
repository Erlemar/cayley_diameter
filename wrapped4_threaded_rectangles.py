"""Stable block exchanges through packets of three consecutive labels."""
from wrapped4_runs import rectangle


def reorder_triples(current, target):
    """Perform each inverted pair exchange once. At least one packet is a triple."""
    word = []
    start = 0
    for i, item in enumerate(target):
        j = current.index(item, i)
        at = start+sum(len(x) for x in current[i:j])
        while j > i:
            other = current[j-1]
            at -= len(other)
            assert len(item) % 3 == 0 or len(other) % 3 == 0
            word.extend(rectangle(len(other), len(item), at))
            current[j-1], current[j] = item, other
            j -= 1
        start += len(item)
    assert current == target
    return word


def exchange_through_triples(initial, target, first, second):
    """The distinguished packets occur as first + second, then second + first."""
    fixed = set(first+second)
    assert [x for x in initial if x in fixed] == first+second
    assert [x for x in target if x in fixed] == second+first
    current = list(initial)
    if not first or not second:
        return reorder_triples(current, target), 0
    cut = initial.index(first[-1])+1
    middle = target.index(second[-1])+1
    want_left = set(target[:middle])
    stay_left = [p for p in initial[:cut] if p in want_left]
    cross_right = [p for p in initial[:cut] if p not in want_left]
    cross_left = [p for p in initial[cut:] if p in want_left]
    stay_right = [p for p in initial[cut:] if p not in want_left]
    word = reorder_triples(current, stay_left+cross_right+cross_left+stay_right)
    widths = [sum(map(len, row)) for row in (stay_left, cross_right, cross_left)]
    start, a, b = widths
    swaps = rectangle(a, b, start)
    word.extend(swaps)
    current = stay_left+cross_left+cross_right+stay_right
    word.extend(reorder_triples(current, target))
    return word, 3*len(swaps)-a*b
