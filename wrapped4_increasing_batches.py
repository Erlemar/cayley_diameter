"""Certified excess prices for increasing batches in a two-guard gathering.

Run with an output path to write the table used by verify_increasing_batch_rate.
Every price is replayed on distinct labels. A row is (size, depth code, excess).
The newest request occupies the least significant ternary digit of the code.
"""

import argparse
from functools import cache
from pathlib import Path

from wrapped4_binary_excess import emit_local_best, inversions, local_excess
from wrapped4_bridge import rotate_linear
from wrapped4_shuffles import emit_sweep, labeled


@cache
def erasure(bits):
    """A cheapest choice among the local word and balanced-substring deletions."""
    best = local_excess(bits), None
    for i in range(len(bits)-2):
        for j in range(i+3, len(bits)+1, 3):
            if i == 0 and j == len(bits):
                continue
            piece = bits[i:j]
            if piece.count('0') % 3:
                continue
            price = erasure(piece)[0]+erasure(bits[:i]+bits[j:])[0]
            if price < best[0]:
                best = price, (i, j)
    return best


def emit_erasure(word, start, bits):
    split = erasure(bits)[1]
    if split is None:
        emit_local_best(word, start, bits)
        return
    i, j = split
    piece = bits[i:j]
    emit_erasure(word, start+i, piece)
    zeros, ones = piece.count('0'), piece.count('1')
    bits = bits[:i]+'0'*zeros+'1'*ones+bits[j:]
    for _ in range(zeros//3):
        start, bits = emit_sweep(word, start, bits, i, True)
    for _ in range(ones//3):
        start, bits = emit_sweep(word, start, bits, i, False)
    emit_erasure(word, start, bits)


def reduced_gaps(size, code):
    residues = [0]*size
    for j in reversed(range(size)):
        code, residues[j] = divmod(code, 3)
    if code:
        raise ValueError('Depth code too large for this batch')
    return [residues[0]]+[(b-a) % 3 for a, b in zip(residues, residues[1:])]


def price_and_word(gaps):
    """Zeros are the requested labels. The first gap contains the two guards."""
    if gaps[0] < 2 or min(gaps) < 0:
        raise ValueError('The first gap needs two unrequested labels')
    small = [v % 3 for v in gaps]
    form = lambda values: ''.join('1'*v+'0' for v in values)
    reduced = form(small)
    price = erasure(reduced)[0]
    if small[0] < 2 and erasure('111'+reduced)[0] < price:
        small[0] += 3
        price = erasure('111'+reduced)[0]
    bits = form(gaps)
    word = []
    at = 0
    for original, kept in zip(gaps, small):
        for _ in range((original-kept)//3):
            _, bits = emit_sweep(word, 0, bits, at, False)
        at += kept+1
    assert bits == form(small)
    emit_erasure(word, 0, bits)
    return price, word


def verify(maximum, output):
    records = []
    turns = 0
    for size in range(1, maximum+1):
        for code in range(3**size):
            gaps = reduced_gaps(size, code)
            gaps[0] += 3*(gaps[0] < 2)
            # Additional exterior and interior triples test the actual lifting step.
            gaps[(code+size) % size] += 3
            price, word = price_and_word(gaps)
            bits = ''.join('1'*v+'0' for v in gaps)
            values = labeled(bits)+list(range(len(bits), max(len(bits), 12)))
            for step in word:
                assert 1 <= abs(step) <= len(values)-3
                rotate_linear(values, step)
            assert values == list(range(len(values)))
            assert 3*len(word)-inversions(bits) == price
            records.append(f'{size} {code} {price}\n')
            turns += len(word)
    if output:
        output.write_text(''.join(records))
    print(f'{len(records):,} increasing batches verified on labeled lines, {turns:,} turns.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, nargs='?')
    parser.add_argument('--maximum', type=int, choices=(8, 9), default=8)
    args = parser.parse_args()
    verify(args.maximum, args.output)
