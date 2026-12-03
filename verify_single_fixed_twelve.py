"""Verify the sharp-cap certificate for arbitrary twelve-site orders and a singleton.

Use --tables DIR for the comparison with the complete census, using the
same seven files as verify_short_twelve_gaps.py.
"""

import argparse
from contextlib import ExitStack
import gzip
from itertools import product
from mmap import ACCESS_READ, mmap
from pathlib import Path
from random import Random

from verify_local_interval import table_index
from verify_padded_twelve_bins import centered_tile
from wrapped4_bridge import apply_affine
from wrapped4_growth import step
from wrapped4_intervals import concatenate, insert_physical_many
from wrapped4_runs import rectangle


WORDS = Path(__file__).with_name("single_fixed_twelve_words.txt.gz")


def local_order(encoded):
    order = tuple(int(c, 16) for c in encoded)
    assert sorted(order) == list(range(12))
    return order


def replay():
    singles = {s: set() for s in (1, 2, 3)}
    pairs = {s: set() for s in (1, 2, 3)}
    enlarged_groups = set()
    with gzip.open(WORDS, "rt") as stream:
        for row in stream:
            kind, change, first, *fields = row.split()
            s, a = int(change), local_order(first)
            assert kind in ("S", "P") and s in singles
            if kind == "S":
                n, cuts, limit = 13, (0, 12), 13
                index = table_index(a)
                assert index not in singles[s]
                singles[s].add(index)
                relative = a + (12,)
            else:
                n, cuts, limit = 25, (0, 12, 24), 52
                second, *fields = fields
                c = local_order(second)
                key = table_index(a), table_index(c)
                assert key not in pairs[s]
                pairs[s].add(key)
                relative = a + tuple(12+v for v in c) + (24,)
            b = n//2-s
            word = tuple(map(int, fields))
            assert len(word) <= limit and all(1 <= abs(v) <= n for v in word)
            source = [(b+v)%n for v in relative]
            assert [v%n for v in apply_affine(source, word)] == list(range(n))
            for cut, direction in product(cuts, (-1, 1)):
                position = cut
                for v in word:
                    position = step(n, position, direction, v)
                assert cut+b-n <= position <= cut+b
            if (kind, s) not in enlarged_groups:
                rng = Random(41717*n+s)
                additions = []
                for j, cut in enumerate(cuts):
                    e = 0 if j == 0 else 3
                    neutral = tuple(range(6)), e, rectangle(6-e, e, 0), ()
                    centered = centered_tile(rng, 12+(kind == "S" and j == 0))
                    additions.append((cut, concatenate([neutral, centered])))
                start, path = insert_physical_many(relative, b, word, additions)
                N = len(start)
                assert len(path) <= (N*N//4+4)//3
                assert [v%N for v in apply_affine(start, path)] == list(range(N))
                enlarged_groups.add((kind, s))
    return singles, pairs


def check_census(directory, singles, pairs):
    with ExitStack() as stack:
        tables = {}
        for j in (3, 4, 5, 6):
            file = stack.enter_context((directory/f"w4_packet_radius_{j}.bin").open("rb"))
            assert file.seek(0, 2) == 479001600
            tables[j] = stack.enter_context(mmap(file.fileno(), 0, access=ACCESS_READ))
        needed = {s: set() for s in singles}
        i = tables[6].find(bytes([13]))
        count = 0
        while i >= 0:
            count += 1
            if tables[5][i] > 10:
                needed[1].add(i)
            if tables[4][i] > 11:
                needed[2].add(i)
            if tables[3][i] > 12 and tables[5][i] > 10:
                needed[3].add(i)
            i = tables[6].find(bytes([13]), i+1)
    assert count == 15815 and [len(needed[s]) for s in (1, 2, 3)] == [15165, 500, 1]
    for s, required in needed.items():
        assert singles[s] <= required
        remaining = required-singles[s]
        assert pairs[s] == set(product(remaining, repeat=2))
        print(f"Quota reduction {s}: {len(singles[s]):,} single words and {len(pairs[s]):,} ordered pairs.")


def check_seven_site_gaps():
    rng = Random(72134)
    for count in range(1, 31):
        for trial in range(36):
            gaps = [5+rng.randrange(2 if trial%2 else 20) for _ in range(count)]
            n = 7*count+sum(gaps)
            offset = 5
            start = 0
            order = list(range(n))
            bins = []
            for i, gap in enumerate(gaps):
                block = order[start:start+7]
                rng.shuffle(block)
                order[start:start+7] = block
                reserve = n%6 if i == 0 else 0
                free, following = divmod(offset+gap-5-reserve, 6)
                assert free >= 0
                bins.append(((start-offset)%n, 6*free+reserve))
                start += 7+gap
                offset = following
            assert start == n and offset == 5
            for i, (at, free) in enumerate(bins):
                assert (at+12+free)%n == bins[(i+1)%count][0]
                assert sorted((order[(at+j)%n]-at)%n for j in range(12)) == list(range(12))
                for j in range(free):
                    site = (at+12+j)%n
                    assert order[site] == site
    for t in range(2, 12):
        assert t*t <= 12*(t-1)+1
    print("1,080 seven-site gap allocations and the eleven-edge counting inequality verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="verify the required orders against the complete census")
    args = parser.parse_args()
    singles, pairs = replay()
    for s in singles:
        endpoints = {j for a in pairs[s] for j in a}
        assert not endpoints & singles[s] and pairs[s] == set(product(endpoints, repeat=2))
        assert len(singles[s])+len(endpoints) == {1: 15165, 2: 500, 3: 1}[s]
    if args.tables:
        check_census(args.tables, singles, pairs)
    check_seven_site_gaps()
