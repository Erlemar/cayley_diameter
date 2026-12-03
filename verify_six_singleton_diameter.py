"""Verify the ordinary six-run bound, or its strict form at n = 3 modulo 6."""

import argparse
import gzip
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_five_run_steps import replay
from verify_twentyone_adjacent_layers import build
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word

PROJECT = Path(__file__).resolve().parent


def parse(row):
    name, *numbers = row.split()
    *widths, c, d, fixed, q, slack = map(int, numbers)
    assert len(widths) == 5 and len(name) == 5
    return name, tuple(widths), c, d, fixed, q, slack


def relative_chart(name, widths):
    starts = [sum(widths[:i]) for i in range(5)]
    displacement = [0] * 5
    relative = list(range(sum(widths)))
    head = 0
    for i in map(int, name):
        displacement[i] = head - starts[i]
        relative[starts[i]:starts[i] + widths[i]] = range(head, head + widths[i])
        head += widths[i]
    return relative, displacement


def layout(name, widths, c, d):
    relative, displacement = relative_chart(name, widths)
    n = len(relative) + c + d
    relative.extend(range(len(relative), n))
    b = c + sum(w for w, delta in zip(widths, displacement) if delta >= 0)
    return [(x + b) % n for x in relative], b


def possible_widths(z, limit):
    return range(z, limit + 1, 3) if z >= 2 else (z,)


def balanced(endpoints, strict):
    """Restore the prescribed imbalance; keep only endpoints of balanced shortenings."""
    last_defect = 66 if strict else 65
    result = []
    for name, widths, c0, d0, fixed, q, _ in endpoints:
        _, disp = relative_chart(name, widths)
        positive = sum(w for w, z in zip(widths, disp) if z > 0)
        negative = sum(w for w, z in zip(widths, disp) if z < 0)
        y0 = widths[fixed] if fixed >= 0 else 0
        # At n>20, d<=4 or both other fixed pieces have length <=4.
        limit = max(20, positive + negative + 24)
        for y in possible_widths(y0, limit):
            for c in possible_widths(c0, limit):
                for e in range(-16, 17):
                    slack = e * e // 4
                    if q + slack > last_defect or (strict and q + slack <= 5):
                        continue
                    d = positive + y + c - negative - e
                    if d not in possible_widths(d0, limit):
                        continue
                    n = positive + negative + y + c + d
                    if n < 15 or (strict and n % 6 != 3):
                        continue
                    if n > 20 and d >= 5 and (c >= 5 or y >= 5):
                        continue
                    grow_w = min(c, d) >= 2
                    grow_y = min(y, d) >= 2
                    if y > c + d and not grow_w:
                        continue
                    if not strict and n <= 20 and not (grow_w or grow_y):
                        continue
                    actual = list(widths)
                    if fixed >= 0:
                        actual[fixed] = y
                    result.append((name, tuple(actual), c, d, fixed, q, slack))
    assert len(result) == len(set(result))
    return result


def line(chart):
    name, widths, c, d, fixed, q, slack = chart
    return ' '.join(map(str, (name, *widths, c, d, fixed, q, slack)))


def grow(chart, board, b, word, packets, dy, dc, dd, strict):
    name, widths, c, d, fixed, _, _ = chart
    widths = list(widths)
    if dy:
        widths[fixed] += dy
    expected, new_b = layout(name, widths, c + dc, d + dd)
    actual = inflated_permutation(board, b, packets)
    n, size = len(board), len(actual)
    assert size == len(expected) and size - n == 2 * (new_b - b)
    assert any(all((expected[(i + t) % size] - t) % size == v for i, v in enumerate(actual))
               for t in range(size))
    moves = inflate_word(n, b, word, packets)
    assert 3 * (len(moves) - len(word)) == new_b * (size - new_b) - b * (n - b)
    assert len(moves) <= (size * size // 4 + 4) // 3 - int(strict)
    replay(actual, moves)
    return len(moves)


def verify_word(chart, word, strict):
    name, widths, c, d, fixed, q, slack = chart
    board, b = layout(name, widths, c, d)
    n = len(board)
    assert n >= 15 and (not strict or n % 6 == 3)
    assert len(word) <= (n * n // 4 + 4) // 3 - int(strict)
    assert sum((board[(i + 1) % n] - v) % n != 1 for i, v in enumerate(board)) == 6
    relative, disp = relative_chart(name, widths)
    assert [i for i, v in enumerate(disp) if not v] == ([] if fixed < 0 else [fixed])
    inversions = sum(u > v for i, u in enumerate(relative) for v in relative[i + 1:])
    assert sum(abs(v - i) for i, v in enumerate(relative)) - inversions == q
    assert n * n // 4 - b * (n - b) == slack
    replay(board, word)
    bounds = all_cut_bounds(envelope(n, word))

    def admissible(sites, sign):
        return [i for i in sites if (bounds[i][1] <= i + b if sign == 1
                                     else bounds[i][0] >= i + b - n)]

    outside = [*range(sum(widths), n), 0]
    plus, minus = admissible(outside, 1), admissible(outside, -1)
    growth = []
    if min(c, d) >= 2:
        assert plus and minus
        growth.append(([(plus[0], 1), (minus[-1], -1)], 0, 3, 3))
    if fixed >= 0 and min(widths[fixed], d) >= 2:
        start = sum(widths[:fixed])
        inside = range(start, start + widths[fixed] + 1)
        inner_plus, inner_minus = admissible(inside, 1), admissible(inside, -1)
        assert (inner_plus and minus) or (inner_minus and plus)
        packets = ([(inner_plus[0], 1), (minus[-1], -1)] if inner_plus and minus
                   else [(inner_minus[-1], -1), (plus[0], 1)])
        growth.append((packets, 3, 0, 3))
    if len(growth) == 2:
        growth.append((growth[0][0] + growth[1][0], 3, 3, 6))
    return len(growth), sum(grow(chart, board, b, word, *case, strict) for case in growth)


def verify(strict):
    flags = ['--strict'] if strict else []
    expected = ((1046, 3924, 580), (1214, 6178, 357)) if strict else ((28, 190, 32), (345, 2928, 388))
    needed = {}
    with TemporaryDirectory() as work:
        program = Path(work) / 'charts'
        build(PROJECT / 'verify_six_singleton_charts.cpp', program)
        for mode, counts in zip(('one', 'two'), expected):
            rows = subprocess.check_output([str(program), mode, *flags], text=True).splitlines()
            initial = [parse(v) for v in rows]
            endpoints = balanced(initial, strict)
            output = subprocess.check_output([str(program), 'price', *flags], text=True,
                                             input=''.join(line(v) + '\n' for v in endpoints))
            left = [parse(v) for v in output.splitlines()]
            assert (len(initial), len(endpoints), len(left)) == counts
            for chart in left:
                key = chart[:4]
                assert key not in needed
                needed[key] = chart
            print(mode, 'fixed-run mode, remaining normalized charts, balanced charts, saved words',
                  *counts, flush=True)
    bank = 'six_singleton_strict_words.txt.gz' if strict else 'six_singleton_words.txt.gz'
    seed_turns = enlarged = grown_turns = 0
    with gzip.open(PROJECT / bank, 'rt') as words:
        for row in words:
            name, *raw = row.split()
            values = list(map(int, raw))
            key = (name, tuple(values[:5]), values[5], values[6])
            length, word = values[7], values[8:]
            assert len(word) == length
            cases, cost = verify_word(needed.pop(key), word, strict)
            seed_turns += length
            enlarged += cases
            grown_turns += cost
    assert not needed
    print('Seed turns', seed_turns, 'enlarged layouts', enlarged, 'enlarged turns', grown_turns, flush=True)


def check_witnesses():
    source_orders = [(0, *tail) for tail in permutations(range(1, 6))]
    assert sum(all((p[(j + 1) % 6] - p[j]) % 6 != 1 for j in range(6)) for p in source_orders) == 36
    assert 36 * 33 * comb(33, 6) == 1315790784
    assignments = 0
    for n in range(11, 75):
        relative = [1, 0, 2, 4, 5, 3, *range(6, n)]
        assert sum((relative[(i+1) % n] - v) % n != 1 for i, v in enumerate(relative)) == 6
        T = n*n//4
        B = (T+4)//3
        if T % 3 == 2:
            lower = (T-3)//3 + (T-3) % 3
            assert n % 6 == 3 and lower == B-1
            continue
        half = n//2
        options = (half-1, half+1) if T % 3 == 1 else (half, n-half)
        a = next(v for v in options if v % 3 == 0)
        b = n-a
        assert min(a,b) >= 3 and a*b//3+1 == B
        if n > 20:
            continue
        # Every minimizing winding has these two forced positive tokens plus zero-displacement ties.
        ties = [i for i in range(n) if relative[i] == i]
        raw = [b+v-i for i,v in enumerate(relative)]
        for extra in combinations(ties, a-2):
            positive = sorted((1, 5, *extra))
            assert sum(raw[i] for i in positive) == a*b-3 == sum(sorted(raw)[:a])
            difference = positive.index(5)-positive.index(1)
            assert difference in (1,2)
            weighted = sum(j*raw[i] for j,i in enumerate(positive))
            assert weighted % 3 == difference % 3 != 0
            assert all(sum((i+k) % a for k in (0,1,2)) % 3 == 0 for i in range(a))
            assignments += 1
    print('Minimizing positive-token assignments in the rank obstruction through 20 sites',
          assignments, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--strict', action='store_true', help='prove B-1 at n = 3 modulo 6, n >= 15')
    check_witnesses()
    verify(parser.parse_args().strict)
