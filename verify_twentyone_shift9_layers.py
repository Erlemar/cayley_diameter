"""Classify the even adjacent-distance layers at 104 and above for a fixed shift-nine four-run."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from math import comb
import os
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_partial_adjacent_maxima import complete_defect, defect
from verify_triple_tiles import turn
from verify_twentyone_rotation_support import defect_counts
from verify_twentyone_twelve_packets import file_hash
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_rotation_words import rotation_word


PROJECT = Path(__file__).resolve().parent


def deletion_control():
    for n in range(2, 8):
        for v in permutations(range(n)):
            for i in range(n - 1):
                if v[i + 1] == i:
                    smaller = [x - (x > i) for j, x in enumerate(v) if j != i + 1]
                    assert defect(v) == 1 + defect(smaller)


def reduced_orders(size=17):
    # The complete list of defect-two orders consists of two orders on each
    # three-site support and the two noncrossing matchings on each four-site support.
    for a, b, c in combinations(range(size), 3):
        yield {a: b, b: c, c: a}
        yield {a: c, c: b, b: a}
    for a, b, c, d in combinations(range(size), 4):
        yield {a: b, b: a, c: d, d: c}
        yield {a: d, d: a, b: c, c: b}


def expand(changes):
    # In the chart at width ten, translate the seam so the four forced arrows
    # are 1->0, 2->1, 3->2, 4->3. Insert them into the 17-site permutation.
    relative = [0, 0, 1, 2, 3] + [0] * 16
    for i, tail in enumerate((0, *range(5, 21))):
        relative[tail] = 4 + changes.get(i, i)
    assert defect(relative) == 4 + defect([changes.get(i, i) for i in range(17)])
    return tuple((relative[(i + 1) % 21] + 9) % 21 for i in range(21))


def census():
    deletion_control()
    maxima = {}
    for b in range(21):
        forced = [(i, (i + 9 - b) % 21) for i in range(4)]
        minimum, _ = complete_defect(21, forced)
        maxima[b] = b * (21 - b) - minimum
    assert {b: x for b, x in maxima.items() if x >= 104} == {9: 108, 10: 106}
    assert [defect_counts(m)[2] for m in range(2, 5)] == [0, 2, 2]
    counts = {q: sum(comb(17, m) * defect_counts(m)[q] for m in range(2, 2*q+1))
              for q in (2, 4)}
    assert counts == {2: 6120, 4: 1_889_720}
    rotation = [(i + 9) % 21 for i in range(21)]
    word = rotation_word(21, 9)
    assert len(word) == 36 and sum(outgoing_counts(minimum_lift(rotation))) == 108
    for move in word:
        turn(rotation, move, cyclic=True)
    assert rotation == list(range(21))
    boards = [expand(changes) for changes in reduced_orders()]
    assert len(set(boards)) == len(boards) == counts[2]
    for board in boards:
        assert board[:4] == (9, 10, 11, 12) and sum(outgoing_counts(minimum_lift(board))) == 104
    assert sum(outgoing_counts(minimum_lift(expand({})))) == 106
    supports = Counter(sum(x != (i + 10) % 21 for i, x in enumerate(p)) for p in boards)
    assert supports == {7: 240, 8: 2240, 9: 3640}
    # No overlap between the two widths: a qualifying board differs on at most
    # eight sites from R_9 or nine from R_10, and these rotations disagree everywhere.
    print('Even labeled layers for the fixed placement', {104: counts[4] + counts[2],
          106: counts[2] + 1, 108: 1}, flush=True)
    return boards


def physical_methods(labeled_boards, tables, cap):
    tables = tables.resolve()
    manifest = (PROJECT / 'twenty_certificate.txt').read_text()
    entries = re.findall(r'^([0-9a-f]{64}) (w4_packet_radius_[0-6]\.bin)$', manifest, re.M)
    assert len(entries) == 7 and len(dict((name, h) for h, name in entries)) == 7
    for digest, name in entries:
        assert file_hash(tables / name) == digest, name
    rows = ''.join(str(label) + ' ' + ' '.join(map(str, p)) + '\n' for label,p in labeled_boards)
    with TemporaryDirectory() as directory:
        exe = Path(directory) / 'terminals'
        subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17',
                        '-pthread', str(PROJECT / 'verify_twentyone_walk_terminals.cpp'),
                        '-o', str(exe)], check=True)
        result = subprocess.run([exe, PROJECT / 'shortened_grid_profiles.txt', tables, str(cap)],
                                input=rows, capture_output=True, text=True, check=True)
    roots = [line for line in result.stdout.splitlines() if line.startswith('Root ')]
    assert not any(line.startswith('Open ') for line in result.stdout.splitlines())
    counts = {}
    for line in roots:
        label, *methods = map(int,line.split()[1:])
        assert label not in counts and len(methods) == 6 and methods[-1] == 0
        counts[label] = methods
    return counts


def physical(boards, tables):
    counts = physical_methods(((0,p) for p in boards),tables,36)
    assert set(counts) == {0}
    methods = counts[0]
    assert sum(methods[:3]) == 6119 and methods[3:] == [1, 0, 0]
    print('Physical checks at budget 36', methods)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--tables', type=Path, help='Directory with the seven width-twelve prices')
    args = parser.parse_args()
    candidates = census()
    if args.tables:
        physical(candidates, args.tables)
