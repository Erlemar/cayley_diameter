"""Verify exact physical reflection distances, including both axes at even size."""
from collections import deque
from itertools import permutations
from math import comb, factorial
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_one_offset_intervals import linear_radius
from verify_triple_tiles import turn
from wrapped4_general import minimum_lift, outgoing_counts


SMALL_WORDS = {
    (5, 0): (-5, -4, -3, -3),
    (6, 0): (-6, -2, -1, 4),
    (6, 1): (-6, 1, -6, 2, 5),
    (7, 0): (-3, -5, -4, -6, -5),
    (8, 0): (-8, -8, 7, -5, -3, -1, -4),
    (8, 1): (-8, 4, -2, -1, -3, -2),
    (9, 0): (-9, -9, 8, 5, -3, -1, 5, 6),
    (10, 0): (-10, -4, 6, 8, -10, 5, -3, -1),
    (10, 1): (-10, -6, 5, -2, -1, -4, -2, 6, -5),
    (11, 0): (-11, -11, -6, 4, -6, 4, -6, 10, 10, -11, -11),
    (12, 0): (-12, -12, -10, -6, -1, -10, 5, -6, 12, -4, -2, 5, 12),
    (12, 1): (-11, -7, 1, -11, 1, -11, 5, -7, 5, -7),
}


def adjacent(n, c):
    h = n//2
    return h*h if n%2 else h*(h-1) + (c%2 == h%2)


def price(k):
    return (k + 2*(k%3))//3


def ball_membership(exe, n, budget, orders):
    data = "".join(" ".join(map(str, p)) + "\n" for p in orders)
    rows = subprocess.check_output([exe, str(n), str(budget)], input=data, text=True).splitlines()
    assert rows[0].split()[:3] == ["Balls", str(n), str(budget)]
    results = {}
    for row in rows[1:]:
        label, reached, *coords = row.split()
        p = tuple(map(int, coords))
        assert label == "Within" and reached in ("0", "1") and p not in results
        results[p] = bool(int(reached))
    assert list(results) == orders
    return results


def control(exe):
    n = 5
    identity = tuple(range(n))
    dist = {identity: 0}
    queue = deque([identity])
    while queue:
        p = queue.popleft()
        for i in range(1, n+1):
            for m in (i, -i):
                child = list(p)
                turn(child, m, cyclic=True)
                q = tuple(child)
                if q not in dist:
                    dist[q] = dist[p] + 1
                    queue.append(q)
    orders = list(permutations(range(n)))
    for budget in (1, 2, 3, 4):
        assert ball_membership(exe, n, budget, orders) == {p: dist[p] <= budget for p in orders}


def verify_small(exe):
    control(exe)
    for (n, c), word in SMALL_WORDS.items():
        p = tuple((c-i)%n for i in range(n))
        floor = price(adjacent(n, c))
        assert floor <= len(word) and (len(word) - floor)%2 == 0
        if floor < len(word):
            assert not ball_membership(exe, n, len(word)-2, [p])[p]
        board = list(p)
        for m in word:
            turn(board, m, cyclic=True)
        assert board == list(range(n))
        print("Reflection", n, "axis", c, "exact distance", len(word), flush=True)


def small_halves(exe):
    expected = {5: (4, 3, 4), 6: (4, 3, 5), 7: (6, 5, 6),
                8: (6, 7, 7), 9: (8, 7, 8), 10: (8, 9, 10)}
    for n, claims in expected.items():
        rows = subprocess.check_output([exe, "--half", str(n)], text=True).splitlines()
        half = []
        entire = []
        for depth, line in enumerate(rows):
            fields = line.split()
            assert fields[::2] == ["Half", "distance", "boards", "full"]
            assert tuple(map(int, fields[1:4:2])) == (n, depth)
            h, all_boards = map(int, fields[5::2])
            assert 0 <= h <= all_boards and all_boards > 0
            half.append(h)
            entire.append(all_boards)
        subgroup = factorial(n//2)*factorial((n+1)//2)
        for sign in (0, 1):
            assert sum(half[sign::2]) == subgroup//2
            assert sum(entire[sign::2]) == factorial(n)//2
        radii = tuple(max(i for i, size in enumerate(half) if size and i%2 == s) for s in (0, 1))
        assert (*radii, len(rows)-1) == claims
        print("Size", n, "balanced-half maxima by sign", radii, "full diameter", len(rows)-1, flush=True)


def check_formula():
    for n in range(5, 3001):
        h = n//2
        for c in range(1 + (n%2 == 0)):
            k = adjacent(n, c)
            a = h if n%2 or (h-1-c)%2 == 0 else h-1
            b = n-a
            assert comb(a, 2) + comb(b, 2) == k
            if a >= 6:
                assert price(comb(a, 2)) + price(comb(b, 2)) == price(k)
                for w in (a, b):
                    t = comb(w, 2)
                    assert linear_radius(w) - ((linear_radius(w)-t)%2) == price(t)
            if n <= 61:
                p = tuple((c-i)%n for i in range(n))
                assert sum(outgoing_counts(minimum_lift(p))) == k
                j = next(j for j in range(n) if (2*j+a-1-c)%n == 0)
                assert all(p[(j+i)%n] == (j+a-1-i)%n for i in range(a))
                assert all(p[(j+a+i)%n] == (j+n-1-i)%n for i in range(b))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_formula()
    with TemporaryDirectory() as directory:
        exe = Path(directory) / "reflection-balls"
        source = Path(__file__).resolve().with_name("verify_small_reflection_balls.cpp")
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", source, "-o", exe], check=True)
        verify_small(exe)
        small_halves(exe)
