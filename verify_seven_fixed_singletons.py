"""Verify the seven-run bound when all singleton runs are fixed at a canonical rotation."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from verify_seven_long_runs import PROJECT, moving_orders
from verify_six_long_runs import layout, residuals, verify_growing_word
from verify_twentyone_adjacent_layers import build
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_runs import sorting_word


BANK = PROJECT / 'seven_fixed_singleton_words.txt.gz'
DIGEST = 'e98367ae4174b8d931404a87047790c611aa74bd67d9f5a3fd90abbc29c87c34'
# Maximum defect, total shapes, shapes passing the excess bound above q=31, saved physical words.
CENSUS = {2: (59, 230700, 110264, 38252), 3: (63, 2442, 519, 9996)}


def maximum_excess(order, seams):
    m = len(order)
    starts = [0]+[i for i in range(1, m) if i in seams or order[i] in seams
                  or order[i] != order[i-1]+1]+[m]
    assert len(starts) == 8-len(seams) and order[0] and order.index(0) in starts
    excess = 14*(len(seams)-1)+20
    for first, last in zip(starts, starts[1:]):
        width = last-first
        assert width >= 2
        if first and order[first]:
            excess += (0, 8, 10)[width%3]
    return excess


def verify(program, fixed, saved):
    high, count, easy_count, exceptions = CENSUS[fixed]
    assert len(saved) == exceptions
    orders = moving_orders(program, fixed, high, count)
    choices = [(g, s) for g, s in residuals(fixed) if 1 in g[:-1]]
    assert len(choices) == (10 if fixed == 2 else 64)
    covered = index = turns = grown = 0
    for (order, seams), defect in sorted(orders.items()):
        if defect <= 31:
            continue
        if maximum_excess(order, seams) <= defect+4:
            covered += 1
            continue
        for gaps, selected in choices:
            chart = order, seams, gaps, selected
            if index in saved:
                word = saved[index]
            else:
                board, _, _ = layout(*chart)
                word, _ = sorting_word(board)
            turns += len(word)
            grown += verify_growing_word(chart, word, 4, index%16 == 0)
            index += 1
    assert covered == easy_count and all(0 <= i < index for i in saved)
    assert index == (1040020 if fixed == 2 else 87168)
    print('Fixed runs', fixed, 'uniform excess covers', covered, 'physical seeds', index,
          'turns', turns, 'grown layouts', (index+15)//16, 'grown turns', grown, flush=True)


def check_example():
    order = (*range(6, 11), *range(6), 13, 14, 11, 12)
    for n in range(18, 101):
        b = n//2
        board, width, _ = layout(order, (11, 13, 15), (1, 1, n-17), b-7)
        starts = [i for i in range(n) if board[i] != (board[i-1]+1)%n]
        widths = [(j-i)%n for i, j in zip(starts, starts[1:]+starts[:1])]
        assert sorted(widths) == sorted((5, 6, 1, 2, 1, 2, n-17))
        assert all((board[i]-i)%n == b for i, w in zip(starts, widths) if w == 1)
        assert width == b and sum(outgoing_counts(minimum_lift(board))) == b*(n-b)-34


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixed', type=int, choices=CENSUS)
    args = parser.parse_args()
    check_example()
    assert sha256(BANK.read_bytes()).hexdigest() == DIGEST
    records = {f: {} for f in CENSUS}
    with gzip.open(BANK, 'rt') as stream:
        for line in stream:
            f, index, length, *word = map(int, line.split())
            assert index not in records[f] and length == len(word)
            records[f][index] = word
    with TemporaryDirectory() as directory:
        program = Path(directory)/'moving-orders'
        build(PROJECT/'verify_seven_long_runs.cpp', program)
        for f in ([args.fixed] if args.fixed else CENSUS):
            verify(program, f, records[f])
