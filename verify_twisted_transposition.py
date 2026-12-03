"""Check uniform bin shifts and one swapped pair of bins with independent internal orders."""
from collections import Counter, deque
from functools import cache
from itertools import product
from random import Random

from agy_branch.verify_eleven_twisted_triples import verify_step1_algebra_and_burnside
from verify_bin_offsets import replay
from verify_four_packet_exceptions import replay_word
from wrapped4_bin_offsets import rooted, short
from wrapped4_general import shifted
from wrapped4_intervals import common_cut, concatenate, insert, physical_word
from wrapped4_triple_tiles import UNITS, labels


def length(tile):
    return len(tile[2]) + len(tile[3])


def five_uniform():
    """At imbalance three choose which two bins to prepare at zero offset."""
    histogram = Counter()
    turns = 0
    for shape in product(range(6), repeat=5):
        circle = shape + shape
        def parts(i):
            return short(circle[i:i+2], 0), short(circle[i+2:i+5], 1)
        start = min(range(5), key=lambda i: sum(map(length, parts(i))))
        tile = concatenate(parts(start))
        word = list(shifted(physical_word(tile), 3*start, 15))
        replay(shape, 1, word)
        histogram[len(word)-12] += 1
        turns += len(word)
    assert histogram == dict(enumerate((311, 450, 721, 2175, 2701, 1263, 155)))
    print('Five-bin noncentral words', sum(histogram.values()), 'turns', turns)


@cache
def gap_plan(size, quota):
    """Uniform charge and pieces for a prescribed seam and a lower-half quota."""
    assert 0 <= 2*quota <= size
    if size == 0:
        return 0, ()
    if size == 1:
        return 5, ((1, 0),)
    choices = []
    if quota == size//2:
        choices.append((1 if 4 <= size <= 7 else 2, ((size, quota),)))
    if quota == 0 and size in (2, 3):
        choices.append((6 if size == 2 else 8, ((size, quota),)))
    if (size, quota) == (4, 1):
        choices.append((4, ((size, quota),)))
    for width in range(1, min(5, size)):
        for take in range(width//2+1):
            if not 0 <= 2*(quota-take) <= size-width:
                continue
            left, a = gap_plan(width, take)
            right, b = gap_plan(size-width, quota-take)
            choices.append((left + right, a+b))
    return min(choices)


def balance_gaps(a, b, t):
    total = t-1
    return min((gap_plan(a, x)[0]+gap_plan(b, total-x)[0], x, total-x)
               for x in range(max(0, total-b//2), min(a//2, total)+1))


def individual_words():
    identity = tuple(range(5))
    words = {identity: ()}
    queue = deque(words)
    while queue:
        p = queue.popleft()
        for start in (0, 1):
            for direction in (-1, 1):
                block = p[start:start+4]
                q = p[:start]+block[direction:]+block[:direction]+p[start+4:]
                if q not in words:
                    words[q] = (-direction*(start+1),) + words[p]
                    queue.append(q)
    prices = [words[u+(3, 4)] for u in UNITS]
    assert [len(w) for w in prices] == [0, 5, 5, 4, 4, 5]
    return prices


def check_transpositions():
    _, ordinary, protected = verify_step1_algebra_and_burnside()
    singles = individual_words()
    for a, b in product(range(6), repeat=2):
        tile = protected[1, 1, a, b]
        assert common_cut(tile, 3) and length(tile) <= 6
        assert length(ordinary[1, 1, a, b]) <= 5
    cases = words = turns = 0
    rng = Random(339107)
    for m in range(7, 66):
        for a in range(m-1):
            b = m-2-a
            for t in range(1, m//2+1):
                h = m-2*t
                if h < 5 and not (h == 4 and a%2 and b%2 and min(a,b) >= 3):
                    continue
                allowance, qa, qb = balance_gaps(a, b, t)
                assert 3+allowance <= 3*(h*h//4)+1+m%2
                cases += 1
                if rng.randrange(500) and not (m <= 15 and (a == 0 or a == 1 or a == b)):
                    continue
                shape = tuple(rng.randrange(6) for _ in range(m))
                prefix = []
                def prepare(start, size, quota):
                    tiles = []
                    for width, take in gap_plan(size, quota)[1]:
                        part = shape[start:start+width]
                        if width == 1:
                            prefix.extend(shifted(singles[part[0]], 3*start, 3*m))
                            tiles.append((tuple(range(3)), 0, (), ()))
                        elif take == width//2:
                            tiles.append(rooted(part, take))
                        else:
                            tiles.append(short(part, take))
                        start += width
                    return concatenate(tiles)
                host = protected[1, 1, shape[0], shape[a+1]]
                if a:
                    host = insert(host, 3, prepare(1, a, qa))
                if b:
                    host = concatenate([host, prepare(a+2, b, qb)])
                word = prefix + physical_word(host)
                y = list(range(m))
                y[0], y[a+1] = y[a+1], y[0]
                image = tuple((3*(y[i]+t)+u)%(3*m) for i, s in enumerate(shape) for u in UNITS[s])
                assert host[1] == 3*t and len(word) <= 3*t*(m-t)+3+allowance
                replay_word(image, word)
                words += 1
                turns += len(word)
    print('Transposition gap and quota checks', cases, 'labeled words', words, 'turns', turns)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    five_uniform()
    check_transpositions()
