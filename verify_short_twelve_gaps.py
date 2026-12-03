"""Verify the centered-cost criterion for twelve-site intervals with any fixed gaps.

Pass --tables DIR to compare the complete exceptional sets with the twelve-site
distance tables produced by certify_packet.cpp.
"""

import argparse
from contextlib import ExitStack
from functools import cache
import gzip
from itertools import combinations_with_replacement, product
from mmap import ACCESS_READ, mmap
from pathlib import Path
from random import Random

from verify_local_interval import RADII, table_index
from verify_padded_twelve_bins import centered_tile
from verify_reversal_charts import toll
from verify_translated_bins import PROFILES
from wrapped4_bridge import apply_affine
from wrapped4_general import shifted, undo
from wrapped4_growth import step
from wrapped4_intervals import concatenate, insert_physical_many


WORDS = Path(__file__).with_name("short_twelve_gap_words.txt.gz")
MIDDLE = (-10, 25, -7, 24, -21, -18, 13, 12, -22, -23, -19, -20,
          -1, -9, -4, -6, -10, -7, 17, -23, -11, -8, -20, 5)


@cache
def subset_prices(size, fixed_width, fixed_lower):
    """Worst achievable charge for each total change, including the final rectangle."""
    worst = [-10**6] * (6*size + 1)
    for types in combinations_with_replacement(range(len(PROFILES)), size):
        costs = {(0, False): 0}
        for kind in types:
            following = {}
            for (previous, used_special), charge in costs.items():
                for change, local in enumerate(PROFILES[kind]):
                    special = change % 3 != 0
                    if used_special and special:
                        continue
                    band = 6 + change if fixed_lower else 6 - change
                    value = charge + 3*local - 36 + change*change + toll(band, fixed_width)
                    state = previous + change, used_special or special
                    following[state] = min(following.get(state, 10**6), value)
            costs = following
        for (change, _), charge in costs.items():
            worst[change] = max(worst[change], charge)
    assert all(v > -10**6 for v in worst)
    return tuple(worst)


def allowances(m, fixed, s):
    """Compare a nonpositive sum, a negative sum, and one untouched centered run."""
    results = [10**6] * 3
    for lower in (False, True):
        total = s + fixed*lower
        for zeros in range(min(m, total//6) + 1):
            change = total - 6*zeros
            for size in range(min(4, m-zeros) + 1):
                if change > 6*size:
                    continue
                # Other lower widths are multiples of three. A special lower
                # quota is at most five. Every other upper width is at least six.
                wide = not lower or 6*m-total-5 >= 2
                proxy = fixed % 3
                if wide or fixed >= 2:
                    proxy += 3
                elif proxy == 0:
                    proxy = 3
                subset = subset_prices(size, proxy, lower)[change]
                rest = int(m > zeros+size)
                charge = 69*zeros + subset
                for i, extra in enumerate((0, -3*rest, 3*rest)):
                    results[i] = min(results[i], charge + extra)
    return results


def check_offsets():
    weak, strict = set(), set()
    one_gap = {}
    checked = 0
    for m, fixed in product(range(2, 9), range(1, 12)):
        for s in range(1, 13):
            d = fixed + 2*s
            allowance = d*d//4 + 4
            a, b, single = allowances(m, fixed, s)
            if a > allowance:
                weak.add((m, fixed, s))
            if b > allowance:
                strict.add((m, fixed, s))
            if fixed == 1:
                one_gap[s] = max(one_gap.get(s, -10**6), single-allowance)
            checked += 1
    assert weak == ({(m, 1, s) for m in range(2, 9) for s in (1, 2, 3)}
                    | {(m, 2, 2) for m in range(2, 9)} | {(2, 1, 4)})
    assert strict == {(2, 1, 3), (2, 1, 4)}
    assert [max(0, one_gap[s]) for s in range(1, 13)] == [5, 5, 5, 2] + [0]*8
    for s in range(13, 19):
        zeros, change = divmod(s, 6)
        j = 6-change
        special = 3*RADII[j] - j*(12-j) + 10 if change else 0
        assert 69*zeros + special + 3 <= (1+2*s)**2//4 + 4
    print(f"{checked} offset and size cases, their two exception lists, and the outer induction verified.")


def join(left, right):
    a, i, first = left
    c, j, second = right
    return a+c, i+j, first+second+toll(a-i, j)+toll(i, c-j)


def check_two_bins():
    for first, second in product(PROFILES, repeat=2):
        # At s=3 on twenty-five sites the global quota is nine.
        best = 10**6
        for j, k, fixed in product(range(7), range(7), range(2)):
            if j+k+fixed != 9:
                continue
            pieces = [(12, j, 3*first[6-j]-j*(12-j)),
                      (12, k, 3*second[6-k]-k*(12-k)), (1, fixed, 0)]
            for r in range(3):
                charge = join(join(pieces[r], pieces[(r+1)%3]), pieces[(r+2)%3])[2]
                best = min(best, charge)
        assert best <= 16
    rng = Random(125361)
    middle = tuple((i-4)%12 for i in range(12)) + tuple(12+(i-4)%12 for i in range(12)) + (24,)
    assert len(MIDDLE) == 24
    assert [v%25 for v in apply_affine([(v+8)%25 for v in middle], MIDDLE)] == list(range(25))
    for direction in (-1, 1):
        cut = 12
        for move in MIDDLE:
            cut = step(25, cut, direction, move)
        assert 12+8-25 <= cut <= 12+8
    for trial in range(50):
        count = trial % 4
        insertions = []
        if count:
            run = concatenate([centered_tile(rng, 12 + int(i == 0 and trial%2)) for i in range(count)])
            insertions.append((12, run))
        mid_source, mid_word = insert_physical_many(middle, 8, MIDDLE, insertions)
        n, b = 25+12*count, 8+6*count
        relative = [(v-b)%n for v in mid_source]
        front, back = [], []
        for start in (0, 12+12*count):
            pre = [rng.choice((-1, 1))*rng.randrange(1, 10) for _ in range(6)]
            post = [rng.choice((-1, 1))*rng.randrange(1, 10) for _ in range(8)]
            local = apply_affine(range(12), undo(pre + list(shifted(post, 4, 12))))
            relative[start:start+12] = [start + (v-4)%12 for v in local]
            front.extend(shifted(pre, start, n))
            back.extend(shifted(post, start+b, n))
        source = [(v+b)%n for v in relative]
        path = front + list(mid_word) + back
        assert len(path) <= (n*n//4+4)//3 and [v%n for v in apply_affine(source, path)] == list(range(n))
    print("All 121 pairs of profiles at imbalance seven and 50 decorated middle words at nine verified.")


def check_words(directory):
    indices = {}
    first_in_group = set()
    with gzip.open(WORDS, "rt") as stream:
        for row in stream:
            size, offset, encoded, *letters = row.split()
            n, b = int(size), int(offset)
            assert (n, b) in ((13, 4), (13, 5), (14, 4))
            order = tuple(int(c, 16) for c in encoded)
            assert sorted(order) == list(range(12))
            key = n, b
            index = table_index(order)
            group = indices.setdefault(key, set())
            assert index not in group
            group.add(index)
            word = tuple(map(int, letters))
            assert len(word) <= {13: 14, 14: 16}[n] and all(1 <= abs(m) <= n for m in word)
            relative = order + tuple(range(12, n))
            source = [(v+b)%n for v in relative]
            assert [v%n for v in apply_affine(source, word)] == list(range(n))
            cuts = (12,) if n == 13 else (12, 13)
            for cut, direction in product(cuts, (-1, 1)):
                at = cut
                for move in word:
                    at = step(n, at, direction, move)
                assert cut+b-n <= at <= cut+b
            if key not in first_in_group:
                rng = Random(915*n+b)
                insertions = [(cut, concatenate([centered_tile(rng), centered_tile(rng)])) for cut in cuts]
                enlarged, path = insert_physical_many(relative, b, word, insertions)
                N = len(enlarged)
                assert len(path) <= (N*N//4+4)//3
                assert [v%N for v in apply_affine(enlarged, path)] == list(range(N))
                first_in_group.add(key)
    assert {k: len(v) for k, v in indices.items()} == {(13, 4): 28, (13, 5): 22996, (14, 4): 28}
    assert indices[13, 4] == indices[14, 4]
    if directory:
        with ExitStack() as stack:
            def read_table(j):
                file = stack.enter_context((directory/f"w4_packet_radius_{j}.bin").open("rb"))
                assert file.seek(0, 2) == 479001600
                return stack.enter_context(mmap(file.fileno(), 0, access=ACCESS_READ))
            six, five, four, three = map(read_table, (6, 5, 4, 3))
            for j, table, extreme in ((4, four, 14), (5, five, 13), (3, three, 15)):
                seen = set()
                value = bytes([extreme])
                i = table.find(value)
                while i >= 0:
                    if six[i] == 12:
                        seen.add(i)
                        if j == 3:
                            assert five[i] <= 11
                    i = table.find(value, i+1)
                if j == 3:
                    assert len(seen) == 33
                else:
                    assert seen == indices[13, j]
    print("All 23,052 guarded words, their protected cuts, and three enlarged words verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="verify the exceptional layers against the full census")
    args = parser.parse_args()
    check_offsets()
    check_two_bins()
    check_words(args.tables)
