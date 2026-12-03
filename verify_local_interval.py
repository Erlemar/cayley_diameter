"""Verify the sharp wrapped bound for every rotation with one arbitrary twelve-site interval."""

from collections import deque
from functools import cache
import gzip
from math import factorial
from mmap import ACCESS_READ, mmap
from pathlib import Path
import sys

from wrapped4_bridge import apply_affine
from wrapped4_growth import all_cut_bounds, envelope, inflate_word, inflated_permutation


RADII = (23, 20, 18, 16, 14, 13, 13)
MASK_RANK = {mask: i for i, mask in enumerate(m for m in range(1 << 12) if m.bit_count() == 6)}
CERTIFICATES = Path(__file__).with_name("local_twelve_seeds.txt.gz")


def parity_lower(area):
    return area // 3 + area % 3


@cache
def small_linear_distances(n):
    identity = bytes(range(n))
    distance = {identity: 0}
    queue = deque([identity])
    while queue:
        p = queue.popleft()
        for i in range(n - 3):
            window = p[i:i + 4]
            for shift in (1, -1):
                q = p[:i] + window[shift:] + window[:shift] + p[i + 4:]
                if q not in distance:
                    distance[q] = distance[p] + 1
                    queue.append(q)
    return distance


@cache
def exchange(a, b):
    """A nonwrapping cost. Infinity means this particular exchange is unavailable."""
    if a*b % 3 == 0:
        return a*b // 3
    if min(a, b) >= 3:
        return parity_lower(a*b)
    u, v = sorted((a, b))
    best = float("inf")
    for h in range(v % 3, min(v, 8 - u) + 1, 3):
        order = bytes(range(u, u + h)) + bytes(range(u))
        dist = small_linear_distances(u+h).get(order, float("inf"))
        best = min(best, dist + u*((v-h)//3))
    return best


def joined_bound(n, b, odd):
    a = n-b
    best = float("inf")
    for j in range(13):
        c, d = a-12+j, b-j
        if min(c, d) < 0:
            continue
        limit = RADII[min(j, 12-j)]
        local = limit - (limit-j-odd) % 2
        best = min(best, local + exchange(12-j, d) + exchange(c, j) + exchange(c, d))
    return best


def rank_order(p):
    z = 0
    for i, v in enumerate(p):
        z = z*(len(p)-i) + sum(a < v for a in p[i+1:])
    return z


def table_index(sigma):
    inv = [sigma.index(j) for j in range(12)]
    mask = sum(1 << j for j, v in enumerate(inv) if v < 6)
    low = rank_order([v for v in inv if v < 6])
    high = rank_order([v for v in inv if v >= 6])
    return (MASK_RANK[mask]*720 + low)*720 + high


def exterior_cuts(sigma, n, word):
    marks = [j for j in range(12) if sigma[j] != j]
    possible = [j for j in range(n) if j <= min(marks) or j > max(marks)]
    bounds = all_cut_bounds(envelope(n, word))
    right = next(j for j in possible if bounds[j][1] <= j+n//2)
    left = next(j for j in possible if bounds[j][0] >= j-n//2)
    return right, left


def rotated_input(sigma, n):
    relative = tuple(sigma) + tuple(range(12, n))
    return [(v+n//2) % n for v in relative]


def check_inflation(sigma, n, word, right, left, k):
    packets = [(right, 1)]*k + [(left, -1)]*k
    source = rotated_input(sigma, n)
    extended = inflated_permutation(source, n//2, packets)
    moves = inflate_word(n, n//2, word, packets)
    size = len(extended)
    assert len(moves) == len(word) + k*(n+3*k)
    assert len(moves) <= (size*size//4+4)//3
    assert [v % size for v in apply_affine(extended, moves)] == list(range(size))
    plain = rotated_input(sigma, size)
    assert any(all(extended[(j+s) % size] == (plain[j]+s) % size for j in range(size))
               for s in range(size))


def verify(directory):
    exceptions = []
    for n in range(19, 40):
        for b in range(n//2 + 1):
            for odd in (0, 1):
                if joined_bound(n, b, odd) > (n*n//4+4)//3:
                    exceptions.append((n, b, odd))
    assert exceptions == [(n, n//2, 1) for n in range(20, 40, 2) if n % 3]
    # Adding three to v adds at most u moves. These six representatives prove
    # 3*exchange(u,v) <= u*v+24 for u=1,2 and every v>=6.
    assert all(3*exchange(u,v) <= u*v+24 for u in (1,2) for v in (6,7,8))

    path = Path(directory) / "w4_packet_radius_6.bin"
    assert path.stat().st_size == factorial(12)
    with path.open("rb") as stream:
        tail = sum(chunk.count(bytes([13])) for chunk in iter(lambda: stream.read(1 << 20), b""))
        assert tail == 15815
        with mmap(stream.fileno(), 0, access=ACCESS_READ) as table, gzip.open(CERTIFICATES, "rt") as data:
            seen = set()
            replayed = 0
            for row in data:
                key, split, *letters = row.split()
                sigma = tuple(int(v, 16) for v in key)
                assert sorted(sigma) == list(range(12)) and sigma not in seen
                assert table[table_index(sigma)] == 13
                seen.add(sigma)
                joint = tuple(map(int, letters))
                split = int(split)
                for n, word in ((14, joint[:split]), (16, joint[split:])):
                    assert len(word) <= (n*n//4+4)//3 and all(1 <= abs(v) <= n for v in word)
                    source = rotated_input(sigma, n)
                    assert [v % n for v in apply_affine(source, word)] == list(range(n))
                    right, left = exterior_cuts(sigma, n, word)
                    if len(seen) % 251 == 1:
                        check_inflation(sigma, n, word, right, left, 1 + len(seen) % 5)
                        replayed += 1
            assert len(seen) == tail
    print(f"{tail:,} distinct central-tail orders, {2*tail:,} seed words and "
          f"{replayed} enlarged words verified; all finite offset checks passed.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python3 verify_local_interval.py TABLE_DIRECTORY with assertions enabled.")
    verify(sys.argv[1])
