"""Stable binary sorting within a prescribed excess over the inversion count.

All turns act on a line with at least twelve physical sites. A shorter active
interval may borrow sites, and its position action fixes the borrowed labels.
"""

from functools import cache
from pathlib import Path
from random import Random

from wrapped4_bridge import rotate_linear
from wrapped4_shuffles import base_plan, emit_base, emit_sweep, labeled


COUNT_MARGIN = (11, 13, 12)
LENGTH_MARGIN = (36, 38, 37, 38, 40, 39, 37, 39, 38)
WEIGHTS = ((1, 0, 1), (0, 1, 1), (1, 1, 3))


def inversions(bits):
    ones = area = 0
    for digit in bits:
        if digit == '1':
            ones += 1
        else:
            area += ones
    return area


@cache
def literal_words():
    result = {}
    for line in Path(__file__).with_name('binary_erasure_words.txt').read_text().splitlines():
        bits, *letters = line.split()
        word = tuple(map(int, letters))
        assert set(bits) == {'0', '1'} and bits not in result
        assert bits.count('0') % 3 == bits.count('1') % 3 == 0
        values = labeled(bits)
        for move in word:
            assert 1 <= abs(move) <= len(bits)-3
            rotate_linear(values, move)
        assert values == sorted(values)
        result[bits] = word
    assert len(result) == 72
    return result


@cache
def local_excess(bits):
    length = base_plan(bits)[0]
    literal = literal_words().get(bits)
    if literal is not None:
        length = min(length, len(literal))
    return 3*length - inversions(bits)


def admissible_suffix(bits, weight):
    a, b, c = weight
    for size in range(3, len(bits)+1, 3):
        part = bits[-size:]
        ones = part.count('1')
        if ones % 3 == 0 and c*local_excess(part) <= a*(size-ones)+b*ones:
            return size
    return 0


def certify_language(weight):
    a, b, c = weight
    surviving = ['']
    maxima = [-1000]*9
    maxima[0] = 0
    levels = []
    while surviving:
        following = []
        for prefix in surviving:
            for bit in '01':
                bits = prefix+bit
                if admissible_suffix(bits, weight):
                    continue
                zeros = bits.count('0')
                ones = len(bits)-zeros
                index = 3*(zeros % 3)+ones % 3
                maxima[index] = max(maxima[index], c*local_excess(bits)-a*zeros-b*ones)
                following.append(bits)
        levels.append(len(following))
        surviving = following
        assert len(levels) <= 29
    margins = [COUNT_MARGIN[i//3] if a and not b else COUNT_MARGIN[i%3] for i in range(9)]
    assert tuple(maxima) == (LENGTH_MARGIN if c == 3 else tuple(margins))
    assert (len(levels), sum(levels)) == ((29, 2839) if c == 3 else (24, 1033))
    return levels


def allowances(zeros, ones):
    return (zeros+COUNT_MARGIN[zeros%3], ones+COUNT_MARGIN[ones%3],
            (zeros+ones+LENGTH_MARGIN[3*(zeros%3)+ones%3])//3)


def binary_bound(zeros, ones):
    if not zeros or not ones:
        return 0
    return min(allowances(zeros, ones))


def emit_local_best(moves, start, bits):
    literal = literal_words().get(bits)
    if literal is None or base_plan(bits)[0] <= len(literal):
        emit_base(moves, start, bits)
    else:
        moves.extend(m+start if m > 0 else m-start for m in literal)


def binary_word(bits, start=0, weight=None):
    """Return signed one-based window starts for sorting the active interval."""
    if set(bits)-{'0', '1'} or start < 0:
        raise ValueError('expected a binary string at a nonnegative start')
    if weight is None:
        charges = allowances(bits.count('0'), bits.count('1'))
        weight = WEIGHTS[min(range(3), key=charges.__getitem__)]
    if weight not in WEIGHTS:
        raise ValueError('unknown weight')
    moves = []
    while bits:
        for end in range(1, min(29, len(bits))+1):
            width = admissible_suffix(bits[:end], weight)
            if width:
                break
        else:
            assert len(bits) < 29
            emit_local_best(moves, start, bits)
            break
        at = end-width
        part = bits[at:end]
        emit_local_best(moves, start+at, part)
        zeros = part.count('0')
        ones = width-zeros
        bits = bits[:at]+'0'*zeros+'1'*ones+bits[end:]
        for _ in range(zeros//3):
            start, bits = emit_sweep(moves, start, bits, at, True)
        for _ in range(ones//3):
            start, bits = emit_sweep(moves, start, bits, at, False)
    return moves


def verify():
    for weight in WEIGHTS:
        certify_language(weight)
    rng = Random(20261122)
    checks = turns = 0
    for size in range(1, 121):
        for _ in range(3):
            bits = ''.join(rng.choice('01') for _ in range(size))
            start = rng.randrange(7)
            host = max(12, start+size+rng.randrange(7))
            for weight, limit in zip(WEIGHTS, allowances(bits.count('0'), bits.count('1'))):
                word = binary_word(bits, start, weight)
                values = list(range(host))
                values[start:start+size] = [start+i for i in labeled(bits)]
                for move in word:
                    assert 1 <= abs(move) <= host-3
                    rotate_linear(values, move)
                assert values == list(range(host))
                assert 3*len(word)-inversions(bits) <= limit
                checks += 1
                turns += len(word)
    print('Verified 72 literal words, all three erasure languages and', checks,
          'padded full words with', turns, 'turns')


if __name__ == '__main__':
    verify()
