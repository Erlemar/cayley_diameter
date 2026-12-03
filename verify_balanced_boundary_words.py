"""Verify the two-interval diameter by replaying boundary words on distinct labels."""
from collections import deque
from math import factorial
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_one_offset_intervals import linear_radius as line_radius
from verify_shifted_endpoints import dual


FARTHEST = {6: 51, 7: 11, 9: 8, 10: 9}


def rotate(board, start, width, direction):
    assert 0 <= start <= len(board) - width and direction in (-1, 1)
    section = board[start:start + width]
    board[start:start + width] = section[direction:] + section[:direction]


def ordinary(board, word, offset=0):
    for move in word:
        assert move
        rotate(board, offset + abs(move) - 1, 4, 1 if move > 0 else -1)


def check_small_census(n, farthest):
    identity = tuple(range(n))
    distance = {identity: 0}
    queue = deque([identity])
    while queue:
        p = queue.popleft()
        for start in range(n - 3):
            for direction in (1, -1):
                board = list(p)
                rotate(board, start, 4, direction)
                q = tuple(board)
                if q not in distance:
                    distance[q] = distance[p] + 1
                    queue.append(q)
    assert len(distance) == factorial(n) and max(distance.values()) == line_radius(n)
    assert {p for p, d in distance.items() if d == line_radius(n)} == set(farthest)


def read_words():
    root = Path(__file__).resolve().parent
    with TemporaryDirectory() as directory:
        exe = Path(directory) / "boundary-words"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                        root / "verify_balanced_boundary_words.cpp", "-o", exe], check=True)
        output = subprocess.check_output([exe], text=True)
    words = {n: {} for n in FARTHEST}
    totals = {}
    for line in output.splitlines():
        row = line.split()
        if row[0] == "Width":
            n, total, radius, count = map(int, row[1::2])
            assert n not in totals and (total, radius) == (factorial(n), line_radius(n))
            totals[n] = count
        elif row[0] == "Order":
            n = int(row[1])
            p = tuple(map(int, row[2:2+n]))
            assert row[2+n] == "word" and sorted(p) == list(range(n)) and p not in words[n]
            word = tuple(map(int, row[3+n:]))
            assert word.count(0) == 1 and len(word) <= line_radius(n) - 1
            before, after = split_word(word)
            board = list(p)
            ordinary(board, before)
            rotate(board, n - 3, 3, 1)
            ordinary(board, after)
            assert board == list(range(n))
            words[n][p] = word
    assert totals == FARTHEST == {n: len(data) for n, data in words.items()}
    for n in (6, 7):
        check_small_census(n, words[n])
    return words


def split_word(word):
    k = word.index(0)
    return word[:k], word[k+1:]


def left_boundary_word(p, words):
    n = len(p)
    # Invert and conjugate by the reversal. Reversing and reflecting the
    # returned word preserves the turn directions and moves the triple to the left.
    inverse_mirrored = dual(p)
    return tuple(0 if m == 0 else (1 if m > 0 else -1) * (n - 2 - abs(m))
                 for m in reversed(words[n][inverse_mirrored]))


def check_pairs(words):
    pairs = 0
    for a, left in words.items():
        for b, right in words.items():
            right_words = {q: split_word(left_boundary_word(q, words)) for q in right}
            for p, word in left.items():
                first, last = split_word(word)
                for q, (preamble, tail) in right_words.items():
                    board = list(p) + [a+x for x in q]
                    ordinary(board, first)
                    ordinary(board, preamble, a)
                    rotate(board, a - 3, 4, 1)
                    rotate(board, a - 1, 4, 1)
                    ordinary(board, last)
                    ordinary(board, tail, a)
                    assert board == list(range(a+b))
                    assert len(word) + len(preamble) + 1 + len(tail) <= line_radius(a) + line_radius(b) - 2
                    pairs += 1
    return pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n in range(12, 3001):
        assert line_radius(n) - line_radius(n-6) == 2*n-7
        a, b = n//2, (n+1)//2
        assert (a%3 != 2 and b%3 != 2) == (n%6 in (0, 1, 2))
    data = read_words()
    pairs = check_pairs(data)
    assert pairs == sum(FARTHEST.values())**2
    print("Farthest inputs by width", FARTHEST)
    print("Products sorted by physical four-cycles on a line", pairs)
