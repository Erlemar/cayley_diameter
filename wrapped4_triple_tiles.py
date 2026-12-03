"""Construct shortest words for a centered rotation of arbitrary three-site bins.

A shape encodes each three-site internal permutation by its lexicographic
index among S_3. The offset supplied to this module is in numbers of bins.
All returned physical letters are signed, one-based four-window starts.
"""

from functools import cache
from itertools import permutations
from pathlib import Path
import gzip

from wrapped4_general import shifted, undo
from wrapped4_intervals import concatenate, insert, physical_word

UNITS = tuple(permutations(range(3)))
ODD = frozenset((1, 2, 5))
INVERSES = tuple(UNITS.index(tuple(p.index(i) for i in range(3))) for p in UNITS)
MIRRORS = tuple(UNITS.index(tuple(2-p[2-i] for i in range(3))) for p in UNITS)
DATA = Path(__file__).with_name("triple_interval_words.txt.gz")


def centers(k):
    return (k//2, (k+1)//2) if k%2 else (k//2,)


def parity(shape):
    return sum(v in ODD for v in shape) % 2


def labels(shape):
    return tuple(3*i+r for i,code in enumerate(shape) for r in UNITS[code])


def mirror(word, n):
    return tuple(-(1 if letter > 0 else -1)*(n-abs(letter)-2) for letter in word)


def equivalents(shape, b, cut, front, back):
    k = len(shape)
    inverted = tuple(INVERSES[v] for v in shape)
    for t, offset, a, c in ((shape, b, front, back),
                             (inverted, k-b, tuple(undo(back)), tuple(undo(front)))):
        yield t, offset, cut, a, c
        reflected = tuple(MIRRORS[v] for v in reversed(t))
        yield reflected, k-offset, k-cut if cut >= 0 else -1, mirror(a, 3*k), mirror(c, 3*k)


def records():
    with gzip.open(DATA, "rt", encoding="ascii") as data:
        for row in data:
            symbols, offset, cut, split, *moves = row.split()
            shape = tuple(map(int, symbols))
            letters = tuple(map(int, moves))
            split = int(split)
            assert 0 <= split <= len(letters)
            yield shape, int(offset), int(cut), letters[:split], letters[split:]


@cache
def catalogue():
    ordinary = {((0,), b): ((), ()) for b in (0, 1)}
    guarded = {}
    for shape, b, d, a, c in records():
        for t, offset, cut, front, back in equivalents(shape, b, d, a, c):
            ordinary.setdefault((t, offset), (front, back))
            if cut >= 0:
                guarded.setdefault((t, offset, cut), (front, back))
    return ordinary, guarded


def get_guarded(shape, b, d):
    words = catalogue()[1].get((shape, b, d))
    return None if words is None else (labels(shape), 3*b, *words)


def small(shape, b):
    """Find a literal or split into smaller centered intervals with matching parity."""
    words = catalogue()[0].get((shape, b))
    if words is not None:
        return labels(shape), 3*b, *words
    for j in range(1, len(shape)):
        left, right = shape[:j], shape[j:]
        if parity(left) and parity(right):
            continue
        for u in centers(j):
            if b-u not in centers(len(right)):
                continue
            a = small(left, u)
            if a is not None:
                c = small(right, b-u)
                if c is not None:
                    return concatenate([a, c])
    return None


def choose_offsets(parts, b):
    offsets = [len(t)//2 for t in parts]
    extra = b-sum(offsets)
    for i, t in enumerate(parts):
        if extra and len(t)%2:
            offsets[i] += 1
            extra -= 1
    assert extra == 0
    return offsets


def join(parts, b, build):
    if len(parts) == 1:
        return build(parts[0], b)
    return concatenate([build(t, u) for t, u in zip(parts, choose_offsets(parts, b))])


def pairs(shape):
    assert len(shape)%2 == 0
    return [shape[i:i+2] for i in range(0, len(shape), 2)]


def few_odd(shape, b):
    """Centered certificate for any interval of at least four bins with at most two odd bins."""
    k = len(shape)
    if k <= 7:
        return small(shape, b)
    odd = [i for i, v in enumerate(shape) if v in ODD]
    if len(odd) < 2:
        if k%2 == 0:
            parts = pairs(shape)
        elif not odd:
            parts = [shape[:5], *pairs(shape[5:])]
        else:
            d = min((odd[0]//2)*2, k-3)
            parts = [*pairs(shape[:d]), shape[d:d+3], *pairs(shape[d+3:])]
        return join(parts, b, small)

    left, last = odd
    gaps = (left, last-left-1, k-last-1)
    kept = [g%2 for g in gaps]
    base_size = 4+k%2
    for i in range(3):
        if 2+sum(kept) < base_size and gaps[i]-kept[i] >= 2:
            kept[i] += 2
    assert 2+sum(kept) == base_size
    start = left-kept[0]
    end = last+1+kept[2]
    d = kept[0]+1
    tail = last-kept[1]
    root = shape[start:left+1]+shape[tail:end]
    middle = shape[left+1:tail]
    outer_left, outer_right = pairs(shape[:start]), pairs(shape[end:])
    root_b = b-len(outer_left)-len(outer_right)-len(middle)//2
    if not middle:
        tile = small(root, root_b)
    else:
        tile = get_guarded(root, root_b, d)
        if tile is None:
            root = root[:d]+middle[:2]+root[d:]
            middle, root_b, d = middle[2:], root_b+1, d+2
            tile = get_guarded(root, root_b, d)
        assert tile is not None
        if middle:
            tile = insert(tile, 3*d, join(pairs(middle), len(middle)//2, small))
    return concatenate([*(small(v, 1) for v in outer_left), tile,
                        *(small(v, 1) for v in outer_right)])


def even_piece(shape, b):
    """The shortest even prefix of size at least four, or the final bounded interval."""
    if len(shape) <= 7:
        return small(shape, b)
    if sum(v in ODD for v in shape) <= 2:
        return few_odd(shape, b)
    assert sum(v in ODD for v in shape[:4]) == 3 and shape[-1] in ODD
    assert all(v not in ODD for v in shape[4:-1])
    d = 4
    count = (len(shape)-5)//2*2
    middle = shape[d:d+count]
    root = shape[:d]+shape[d+count:]
    tile = get_guarded(root, b-count//2, d)
    assert tile is not None
    return insert(tile, 3*d, join(pairs(middle), count//2, small))


def split_sizes(shape, lengths):
    result = []
    start = 0
    for size in lengths:
        result.append(shape[start:start+size])
        start += size
    assert start == len(shape)
    return result


def anchored(shape, b, start):
    k = len(shape)
    start = (start+4)%k
    ordered = shape[start:]+shape[:start]
    pending, last = ordered[:-4], ordered[-4:]
    pieces = []
    while len(pending) >= 4:
        length = 4
        odd = parity(pending[:length])
        while odd:
            odd ^= pending[length] in ODD
            length += 1
        pieces.append(pending[:length])
        pending = pending[length:]
    pieces.append(pending+last)
    return start, join(pieces, b, even_piece)


def periodic(shape, b):
    k = len(shape)
    if parity(shape):
        if k%2 == 0:
            return 0, join(split_sizes(shape, [2]+[4]*((k-2)//4)), b, small)
        counts = [5]
        if (k-5)%4:
            counts.append(6)
        counts += [4]*((k-sum(counts))//4)
        return 0, join(split_sizes(shape, counts), b, small)
    if sum(v in ODD for v in shape[:4]) == 1:
        return 0, join(split_sizes(shape, [8]*(k//8)), b, few_odd)
    if k == 8:
        for start in range(8):
            order = shape[start:]+shape[:start]
            for size in (1, 2, 3):
                prefix = order[:size]
                if parity(prefix):
                    continue
                for u in centers(size):
                    first = small(prefix, u)
                    if first is not None:
                        rest = small(order[size:], b-u)
                        if rest is not None:
                            return start, concatenate([first, rest])
        raise AssertionError("The eight-bin parity-pattern gate failed.")
    start = next(i for i, v in enumerate(shape) if v not in ODD)
    order = shape[start:]+shape[:start]
    sizes = [6, 5, 6, 7] if (k//8)%2 else []
    sizes += [6, 5, 5]*((k-sum(sizes))//16)
    return start, join(split_sizes(order, sizes), b, small)


def sorting_word(shape, b=None):
    """Sort rho_(3b) of the bin-wise shape; b is either centered bin offset."""
    shape = tuple(shape)
    k = len(shape)
    if k < 4 or any(v not in range(6) for v in shape):
        raise ValueError("Use at least four bins with internal symbols zero through five.")
    if b is None:
        b = k//2
    if b not in centers(k):
        raise ValueError("Choose a centered offset in numbers of bins.")
    if k <= 7:
        tile = small(shape, b)
        start = 0
    else:
        target = parity(shape)
        extended = shape+shape[:3]
        anchor = next((i for i in range(k) if parity(extended[i:i+4]) == target), None)
        start, tile = periodic(shape, b) if anchor is None else anchored(shape, b, anchor)
    word = list(shifted(physical_word(tile), 3*start, 3*k))
    assert len(word) == 3*b*(k-b)+parity(shape)
    return word
