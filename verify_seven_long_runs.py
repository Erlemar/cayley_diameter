"""Replay the upper bound for seven maximal increasing runs of width at least two."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_six_long_runs import layout, rectangle_word, residuals, shapes, verify_growing_word
from verify_twentyone_adjacent_layers import build
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_runs import sorting_word


PROJECT = Path(__file__).resolve().parent
BANK = PROJECT / 'seven_width_two_words.txt.gz'
BANK_SHA = '79d3bd38cf47db1e0ff4adaea838a722ae19e4d78b1bbfe507104bb8b4e6baec'
SAVING_BANK = PROJECT / 'seven_width_two_saving_words.txt.gz'
SAVING_SHA = '6a0e17c977036ca1d72a96d2f2831c427e7518c48ab09de48fd55e42d076c42e'
# Moving orders through q=31, orders through q=25, saved words, middle charts and turns.
CENSUS = {
    1: (82600, 16336, 1521, 66264, 2194956),
    2: (16434, 5690, 20189, 21488, 658448),
    3: (561, 339, 12373, 666, 19516),
}
SAVING_CENSUS = {
    1: (272917, 82600, 13197, 190317, 7522245),
    2: (36722, 16434, 66501, 40576, 1425896),
    3: (840, 561, 21674, 837, 27759),  # Includes 60 enlarged seeds.
}
RESTORE = {7397, 7405, 7431, 7554, 7563, 7591, 7669, 7677, 7705,
           36791, 36799, 36825, 36948, 36957, 36985, 37063, 37071, 37099}


def read_words(bank, digest, census):
    assert sha256(bank.read_bytes()).hexdigest() == digest
    records = {f: {} for f in census}
    with gzip.open(bank, 'rt') as stream:
        for line in stream:
            f, index, length, *word = map(int, line.split())
            assert index >= 0 and index not in records[f] and len(word) == length
            records[f][index] = word
    assert all(len(records[f]) == census[f][2] for f in records)
    return records


def moving_orders(program, fixed, high, expected_orders):
    result = subprocess.run([str(program), str(fixed), str(high)],
                            check=True, capture_output=True, text=True)
    found = {}
    for line in result.stdout.splitlines():
        f, defect, m, *values = map(int, line.split())
        assert f == fixed and 0 <= defect <= high and len(values) == m+f
        order, seams = tuple(values[:m]), tuple(values[m:])
        assert sorted(order) == list(range(m)) and seams[-1] == m
        assert tuple(sorted(set(seams))) == seams and (order, seams) not in found
        found[order, seams] = defect
    assert len(found) == expected_orders
    assert Counter(q for q in found.values() if q <= 10) == ({8: 6, 10: 6} if fixed == 3 else {})
    independent_limit = min(high, 37) if fixed == 3 else 14
    independent = shapes(2, 0, independent_limit, 7, (fixed,))
    assert independent == {k: q for k, q in found.items() if q <= independent_limit}
    return found


def verify_fixed(program, fixed, saved, allowance, census):
    # Six rectangles have total excess at most 30, or 36 for an odd width-two quota.
    high = 35-allowance
    low_limit = 29-allowance
    orders = moving_orders(program, fixed, high, census[fixed][0])
    low = sorted(k for k, q in orders.items() if q <= low_limit)
    assert len(low) == census[fixed][1]
    quotas = residuals(fixed)
    assert len(quotas) == (9, 35, 123)[fixed-1]
    index = seed_moves = grown_moves = grown_count = 0
    restore = RESTORE if allowance == -2 and fixed == 3 else set()
    enlarged = set()
    for order, seams in low:
        for gaps, selected in quotas:
            chart = order, seams, gaps, selected
            if index in restore:
                short = sum(g < 2 for g in gaps)
                assert short and index not in saved
                restored = tuple(g+3*(g < 2) for g in gaps)
                for taking in range(short+1):
                    enlarged.add((order, seams, restored, selected+3*taking))
                index += 1
                continue
            if index in saved:
                word = saved[index]
            else:
                board, _, _ = layout(*chart)
                assert len(board) >= 12
                word, _ = sorting_word(board)
            seed_moves += len(word)
            grow = index % 16 == 0
            grown_moves += verify_growing_word(chart, word, allowance, grow)
            grown_count += grow
            index += 1
    if restore:
        assert len(enlarged) == 60 and max(restore) < index
    initial = index
    for chart in sorted(enlarged):
        word = saved[index]
        seed_moves += len(word)
        grown_moves += verify_growing_word(chart, word, allowance, True)
        grown_count += 1
        index += 1
    assert all(i < index and i not in restore for i in saved)
    middle_charts = middle_moves = 0
    for (order, seams), q in orders.items():
        if q <= low_limit:
            continue
        for selected in range(1, 2*fixed, 2):
            middle_charts += 1
            middle_moves += rectangle_word((order, seams, (2,)*fixed, selected), allowance)
    assert (middle_charts, middle_moves) == census[fixed][3:]
    print('Fixed runs', fixed, 'orders', len(orders), 'initial charts', initial, 'physical seeds',
          index-len(restore), 'turns', seed_moves, 'grown layouts', grown_count, 'grown turns', grown_moves,
          'middle charts', middle_charts, 'middle turns', middle_moves, flush=True)


def count_boards():
    orders = [(0, *p) for p in permutations(range(1, 7))]
    count = sum(all((p[(i+1) % 7]-p[i]) % 7 != 1 for i in range(7)) for p in orders)
    assert count == 229
    for n in range(14, 19):
        starts = sum(all((s[(i+1) % 7]-s[i]) % n >= 2 for i in range(7))
                     for s in combinations(range(n), 7))
        assert 7*starts == n*comb(n-8, 6)
    assert 33**2*count*comb(25, 6)//7 == 6309339300


def check_witness():
    order = (2, 3, 0, 1, 6, 7, 4, 5)
    for n in range(14, 151):
        b = n//2
        board, width, _ = layout(order, (2, 4, 8), (2, 2, n-12), b-4)
        starts = [i for i in range(n) if board[i] != (board[i-1]+1)%n]
        assert len(starts) == 7 and min((j-i)%n for i, j in zip(starts, starts[1:]+starts[:1])) >= 2
        swaps = sum(outgoing_counts(minimum_lift(board)))
        assert width == b and swaps == b*(n-b)-8
        target = (n*n+15)//12
        maximal_area = b*(n-b)
        assert swaps//3+swaps%3 == target-{0: 3, 1: 2, 2: 4}[maximal_area%3]


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixed', type=int, choices=CENSUS, help='check just this fixed-run count')
    parser.add_argument('--save-two', action='store_true', help='check the uniform two-turn saving')
    args = parser.parse_args()
    count_boards()
    check_witness()
    allowance, census, bank, digest = ((-2, SAVING_CENSUS, SAVING_BANK, SAVING_SHA)
                                       if args.save_two else (4, CENSUS, BANK, BANK_SHA))
    records = read_words(bank, digest, census)
    with TemporaryDirectory() as scratch:
        program = Path(scratch) / 'moving-orders'
        build(PROJECT / 'verify_seven_long_runs.cpp', program)
        for fixed in ([args.fixed] if args.fixed else CENSUS):
            verify_fixed(program, fixed, records[fixed], allowance, census)
