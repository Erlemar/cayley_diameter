"""Verify that arbitrary twelve-site intervals can share a stationary interval at every offset."""

import argparse
import gzip
from functools import cache
from itertools import product
from mmap import ACCESS_READ, mmap
from pathlib import Path
from random import Random

from verify_local_interval import CERTIFICATES, RADII, rotated_input, table_index
from verify_reversal_charts import join_regions, mirror, toll
from wrapped4_bridge import apply_affine
from wrapped4_general import inverse_lift, shifted, undo
from wrapped4_growth import all_cut_bounds, envelope, step
from wrapped4_intervals import check, concatenate, insert_physical_many
from wrapped4_runs import rectangle


SUPPLEMENT = Path(__file__).with_name("padded_twelve_words.txt")
TWO_SITE = Path(__file__).with_name("two_site_padding_words.txt")


def cap(n):
    return (n*n//4+4)//3


def old_records():
    with gzip.open(CERTIFICATES, "rt") as stream:
        for row in stream:
            key, split, *moves = row.split()
            order = tuple(int(c, 16) for c in key)
            split = int(split)
            word = tuple(map(int, moves))
            yield 14, order, word[:split]
            yield 16, order, word[split:]


def reorient(n, order, word):
    """Translate the support inside its twelve sites, also trying inverse and reflection."""
    half = n//2
    inverse = tuple(inverse_lift(order))
    for first, path in ((order, word), (inverse, tuple(shifted(undo(word), -half, n)))):
        reflected = tuple(11-v for v in reversed(first))
        for local, literal in ((first, path), (reflected, tuple(shifted(mirror(n, path), 12, n)))):
            bounds = all_cut_bounds(envelope(n, literal))
            protected = {i for i, (lo, hi) in enumerate(bounds) if i-half <= lo and hi <= i+half}
            moved = [i for i, v in enumerate(local) if v != i]
            for offset in range(-min(moved), 12-max(moved)):
                if (-offset)%n in protected and (12-offset)%n in protected:
                    target = list(range(12))
                    for i in moved:
                        target[i+offset] = local[i]+offset
                    yield (n, tuple(target)), tuple(shifted(literal, offset, n))


def replay(n, order, word):
    """Follow distinct labels and both individual cut paths at both endpoints."""
    assert len(word) <= cap(n) and all(1 <= abs(v) <= n for v in word)
    assert [v%n for v in apply_affine(rotated_input(order, n), word)] == list(range(n))
    for start in (0, 12):
        for direction in (-1, 1):
            cut = start
            for move in word:
                cut = step(n, cut, direction, move)
            assert 0 <= direction*(cut-start) <= n//2


def certificate_bank():
    required = set()
    paths = {}
    for n, order, word in old_records():
        key = n, order
        assert key not in required and sorted(order) == list(range(12))
        required.add(key)
        for key, literal in reorient(n, order, word):
            paths.setdefault(key, literal)
    assert len(required) == 31630
    missing = required-paths.keys()
    assert [sum(n == s for n, _ in missing) for s in (14, 16)] == [256, 8]
    for row in SUPPLEMENT.read_text().splitlines():
        if row.startswith("#"):
            continue
        size, encoded, *moves = row.split()
        key = int(size), tuple(int(c, 16) for c in encoded)
        assert key in missing
        missing.remove(key)
        paths[key] = tuple(map(int, moves))
    assert not missing
    for n, order in required:
        replay(n, order, paths[n, order])
    print(f"{len(required):,} guarded words replayed, including 264 supplemental records.")
    return {key: paths[key] for key in sorted(required)}


def centered_tile(rng, cost=12):
    # At quota six, a word of cost twelve has zero charge and even relative sign.
    moves = [rng.choice((-1, 1))*rng.randrange(1, 10) for _ in range(cost)]
    split = rng.randrange(cost+1)
    front, back = moves[:split], moves[split:]
    physical = front+list(shifted(back, 6, 12))
    source = apply_affine(range(12), undo(physical))
    return tuple((v-6)%12 for v in source), 6, front, back


def check_insertions(bank):
    rng = Random(203925)
    turns = 0
    keys = list(bank)
    for trial in range(120):
        n, order = rng.choice(keys)
        left = [centered_tile(rng) for _ in range(trial%3)]
        right = [centered_tile(rng) for _ in range(trial//3%3)]
        padding = 6*(1+trial%3)
        half = padding//2
        right.append((tuple(range(padding)), half, rectangle(half, half, 0), ()))
        insertions = [(cut, concatenate(tiles)) for cut, tiles in ((0, left), (12, right)) if tiles]
        for _, tile in insertions:
            check(tile)
        seed = order+tuple(range(12, n))
        source, word = insert_physical_many(seed, n//2, bank[n, order], insertions)
        size = len(source)
        expected = []
        for local in [*(tile[0] for tile in left), order, *(tile[0] for tile in right),
                      tuple(range(n-12))]:
            start = len(expected)
            expected.extend(start+v for v in local)
        assert source == [(v+size//2)%size for v in expected]
        assert len(word) == len(bank[n, order])+(size*size-n*n)//12 <= cap(size)
        assert [v%size for v in apply_affine(source, word)] == list(range(size))
        turns += len(word)
    print(f"120 simultaneous enlargements replayed on distinct labels, {turns:,} signed turns.")
    for trial in range(60):
        n, order = rng.choice(keys)
        quotas = [3*rng.randrange(3) for _ in range(4)]
        neutral = [(tuple(range(6)), e, rectangle(6-e, e, 0), ()) for e in quotas]
        first = concatenate([neutral[0], centered_tile(rng), neutral[1]])
        second = concatenate([neutral[2], centered_tile(rng), neutral[3]])
        source, path = insert_physical_many(order+tuple(range(12, n)), n//2,
                                             bank[n, order], [(0, first), (12, second)])
        size = len(source)
        b = n//2+first[1]+second[1]
        assert 3*len(path)-b*(size-b) == 3*len(bank[n, order])-(n//2)**2
        assert len(path) <= cap(size) and [v%size for v in apply_affine(source, path)] == list(range(size))
    print("60 physical enlargements with independently assigned fixed six-site quotas verified.")


def outer_charge(t):
    groups, r = divmod(t, 6)
    return 69*groups+(0 if r == 0 else 21 if r <= 3 else 69)+13


def short_padding_price(h, q, b, parity, end_sign):
    """Numerator 3J for a centered run, zero-quota bins and one bin beside the buffer."""
    n = 12*q+h
    area = b*(n-b)
    candidates = []
    e = b-6*q
    if 0 <= e <= h:
        candidates.append(area+3*parity+toll(e, h-e))
    for zeros in range(min(q, 4)):
        centered = q-zeros-1
        for j in range(13):
            e = b-6*centered-j
            if not 0 <= e <= h:
                continue
            local = RADII[min(j, 12-j)]
            local -= (local-j*(12-j)-end_sign)%2
            remainder = 3*int(centered > 0)
            if zeros == 0:
                remainder = 3*(parity^end_sign)
            excess = (69*zeros+remainder+3*local-j*(12-j)
                      +toll(e, h-e)+toll(12-j, e)+toll(j, h-e))
            candidates.append(area+excess)
    if n%3 == 0 and parity and 0 < n-2*b <= 2:
        for j in (5, 7):
            e = b-6*(q-1)-j
            if 0 <= e <= h and e%3 == (h-e)%3 == 0:
                candidates.append(area+4)
    if n == 2*b and parity and n%3:
        # The separately verified physical half-turn construction.
        candidates.append(3*cap(n))
    assert candidates
    bound = min(candidates)//3
    return bound-(bound-area-parity)%2


def check_prices():
    short_cases = 0
    for h in range(6, 12):
        for q in range(1, 6):
            n = 12*q+h
            for d in range(n%2, min(17, n)+1, 2):
                for parity in (0, 1):
                    for end_sign in ((parity,) if q == 1 else (0, 1)):
                        assert short_padding_price(h, q, (n-d)//2, parity, end_sign) <= cap(n)
                        short_cases += 1
        for d in range(18+h%2, 30, 2):
            assert outer_charge((d-h)//2) <= d*d//4+4
    for h in (12, 13):
        for t in range(1, 7):
            assert outer_charge(t) <= (h+2*t)**2//4+4
    print(f"{short_cases:,} short-padding price checks and the outer induction bases verified.")


@cache
def interval_prices(tiles):
    """Minimize the threefold charge over binary joins of this linear list."""
    size = sum(v if kind == "F" else 12 for kind, v in tiles)
    parity = sum(v for kind, v in tiles if kind != "F")%2
    if len(tiles) == 1:
        kind, v = tiles[0]
        if kind == "F":
            return tuple(toll(e, v-e) for e in range(v+1))
        if kind == "C":
            return tuple(3*v if j == 6 else 99999 for j in range(13))
        radii = [RADII[min(j, 12-j)] for j in range(13)]
        return tuple(3*(r-(r-j-v)%2)-j*(12-j) for j, r in enumerate(radii))
    prices = [99999]*(size+1)
    if all(kind != "F" for kind, _ in tiles):
        prices[size//2] = 3*parity
    for split in range(1, len(tiles)):
        left, right = interval_prices(tiles[:split]), interval_prices(tiles[split:])
        a, b = len(left)-1, len(right)-1
        for i, first in enumerate(left):
            for j, second in enumerate(right):
                charge = first+second+toll(a-i, j)+toll(i, b-j)
                prices[i+j] = min(prices[i+j], charge)
    return tuple(prices)


def check_shortest_buffers():
    cases = 0
    exceptions = set()
    for h in range(2, 6):
        for q in (2, 3):
            n = 12*q+h
            for signs in product((0, 1), repeat=q):
                units = [("C" if q == 3 and i == 1 else "B", s) for i, s in enumerate(signs)]
                layouts = set()
                for split in range(h):
                    fixed = [("F", h)] if not split else [("F", split), ("F", h-split)]
                    pieces = tuple(fixed+units)
                    layouts.update(pieces[i:]+pieces[:i] for i in range(len(pieces)))
                prices = [interval_prices(layout) for layout in layouts]
                parity = sum(signs)%2
                for d in range(n%2, 25, 2):
                    b = (n-d)//2
                    if d == 0 and parity and n%3:
                        continue
                    if parity and n%3 == 0 and d in (1, 2):
                        if any(0 <= b-6*(q-1)-j <= h and (b-j)%3 == 0 for j in (5, 7)):
                            continue
                    if min(price[b] for price in prices) > 3*cap(n)-b*(n-b):
                        exceptions.add((h, q, d, signs))
                    cases += 1
        for d in range(25+(h+1)%2, 37, 2):
            assert outer_charge((d-h)//2) <= d*d//4+4
    expected = {(2, 2, 0, (1, 1)), (2, 2, 6, (0, 0)),
                (2, 3, 0, (1, 0, 1)), (2, 3, 4, (0, 1, 0)),
                (2, 3, 6, (0, 0, 0)), (2, 3, 6, (0, 1, 1)),
                (2, 3, 6, (1, 1, 0)), (2, 3, 6, (0, 1, 0)),
                (2, 3, 8, (0, 1, 0))}
    assert exceptions == expected
    print(f"{cases} endpoint and middle-run profiles, nine exceptional cases at two fixed sites.")


def check_two_site_words(directory):
    indices = set()
    rng = Random(18471)
    for row in TWO_SITE.read_text().splitlines():
        if row.startswith("#"):
            continue
        key, *letters = row.split()
        order = tuple(int(c, 16) for c in key)
        index = table_index(order)
        assert sorted(order) == list(range(12)) and index not in indices
        indices.add(index)
        word = tuple(map(int, letters))
        assert len(word) <= 16 and all(1 <= abs(v) <= 14 for v in word)
        seed = order+(12, 13)
        start = [(4+v)%14 for v in seed]
        assert [v%14 for v in apply_affine(start, word)] == list(range(14))
        for direction in (-1, 1):
            cut = 12
            for m in word:
                cut = step(14, cut, direction, m)
            assert 12+4-14 <= cut <= 12+4
        inner = concatenate([centered_tile(rng) for _ in range(1+len(indices)%3)])
        source, path = insert_physical_many(seed, 4, word, [(12, inner)])
        n = len(source)
        assert len(path) <= cap(n) and [v%n for v in apply_affine(source, path)] == list(range(n))
    assert len(indices) == 22
    if directory:
        from contextlib import ExitStack
        with ExitStack() as stack:
            tables = []
            for j in (4, 5, 6):
                file = stack.enter_context((directory/f"w4_packet_radius_{j}.bin").open("rb"))
                assert file.seek(0, 2) == 479001600
                tables.append(stack.enter_context(mmap(file.fileno(), 0, access=ACCESS_READ)))
            four, five, six = tables
            tail = set()
            i = four.find(bytes([14]))
            while i >= 0:
                if five[i] == 13 and six[i] == 12:
                    tail.add(i)
                i = four.find(bytes([14]), i+1)
            assert tail == indices
    print("22 asymmetric seed words and centered enlargements verified.")


def clean_partition(n, bad):
    """Find a fixed buffer and a twelve-site grid using only cuts outside bad."""
    if not n%12:
        for s in range(12):
            if all((s+12*i)%n not in bad for i in range(n//12)):
                return s, 0
    else:
        h = 2+(n-2)%12
        for s in range(n):
            if all((s+i)%n not in bad for i in range(h+1)) and all(
                (s+i)%n not in bad for i in range(h+12, n, 12)
            ):
                return s, h
    return None


def check_traffic():
    rng = Random(145391)
    thresholds = []
    for t in range(1, 12):
        # Above 319, even the longest possible buffer and t=11 fit.
        last = max((n for n in range(21, 320) if n%12
                    and (n+t-1)//t < 2+(n-2)%12+t+2), default=20)
        thresholds.append(last+1)
    assert thresholds == [21, 26, 50, 62, 86, 110, 146, 170, 206, 230, 266]
    checked = 0
    for t, threshold in enumerate(thresholds, 1):
        for n in range(threshold, threshold+36):
            for clustered in (False, True):
                if clustered:
                    anchor = rng.randrange(n)
                    bad = {(anchor+i)%n for i in rng.sample(range(min(n, t+5)), t)}
                else:
                    bad = set(rng.sample(range(n), t))
                s, h = clean_partition(n, bad)
                # Swapping entries across bad cuts is allowed arbitrarily often.
                relative = list(range(n))
                for _ in range(8*t):
                    i = rng.choice(sorted(bad))
                    relative[i-1], relative[i] = relative[i], relative[i-1]
                order = [(relative[(s+i)%n]-s)%n for i in range(n)]
                assert order[:h] == list(range(h))
                assert all(sorted(order[j:j+12]) == list(range(j, j+12))
                           for j in range(h, n, 12))
                checked += 1
    print(f"{checked} cyclic partitions and their labeled actions verified.")


def check_seven_site_intervals():
    rng = Random(65023)
    trials = 0
    for count in range(1, 31):
        for trial in range(36):
            gaps = [rng.randrange(7, 23) for _ in range(count)]
            # The extra sites are measured after allocating five fixed sites to each slot.
            extra = [g-5 for g in gaps]
            n = 7*count+sum(gaps)
            residual = n%6
            if residual == 1:
                residual = 7
            x = [5]
            free = []
            for i, r in enumerate(extra):
                reserve = residual if i == 0 else 0
                units, next_x = divmod(x[-1]+r-reserve, 6)
                assert units >= 0
                free.append(6*units+reserve)
                x.append(next_x)
            assert x[0] == x[-1]
            at = 0
            order = list(range(n))
            starts = []
            for i, gap in enumerate(gaps):
                sigma = list(range(7))
                rng.shuffle(sigma)
                order[at:at+7] = [at+v for v in sigma]
                starts.append((at-x[i])%n)
                at += 7+gap
            assert at == n
            for i, start in enumerate(starts):
                next_start = starts[(i+1)%count]
                assert (start+12+free[i])%n == next_start
                assert sorted((order[(start+j)%n]-start)%n for j in range(12)) == list(range(12))
                for j in range(free[i]):
                    site = (start+12+j)%n
                    assert order[site] == site
                assert free[i]%6 == (residual%6 if i == 0 else 0)
            trials += 1
    print(f"{trials:,} seven-site layouts verified, with up to thirty independently permuted intervals.")


def check_scattered_prices(directory):
    rng = Random(668120)
    turns = 0
    for trial in range(100):
        count = rng.randrange(2, 9)
        costs = [rng.randrange(9, 14) for _ in range(count-1)]
        costs.append(min(12, 12*count-sum(costs)))
        tiles = [centered_tile(rng, cost) for cost in costs]
        fixed = rng.randrange(12, 30)
        entries = tiles+[None]*fixed
        rng.shuffle(entries)
        e = trial%(fixed+1)
        remaining = e
        left, right = [], []
        for tile in entries:
            group = left if remaining else right
            if tile is None:
                assigned = int(remaining > 0)
                tile = (tuple(range(1)), assigned, (), ())
                remaining -= assigned
            group.append(tile)
        sigma, b, front, back = join_regions(left, right)
        n = len(sigma)
        path = list(shifted(front, 0, n))+list(shifted(back, b, n))
        assert [v%n for v in apply_affine([(x+b)%n for x in sigma], path)] == list(range(n))
        assert 3*len(path) <= b*(n-b)+toll(e, fixed-e) and len(path) <= cap(n)
        turns += len(path)
    histogram = [1, 24, 420, 6316, 81342, 852220, 6718381, 35092420, 106039352,
                 165869389, 123798713, 37664616, 2862591, 15815]
    if directory:
        with (directory/"w4_packet_radius_6.bin").open("rb") as stream:
            observed = [0]*len(histogram)
            for data in iter(lambda: stream.read(4 << 20), b""):
                for j in range(len(histogram)):
                    observed[j] += data.count(bytes([j]))
            assert observed == histogram
    assert sum(histogram) == 479001600
    assert 100*sum(c*50**j for j, c in enumerate(histogram)) < sum(histogram)*50**12
    print(f"100 irregularly spaced labeled words ({turns:,} turns) and the counting bound verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="also verify the 22 orders against the twelve-site census")
    args = parser.parse_args()
    check_prices()
    check_shortest_buffers()
    check_two_site_words(args.tables)
    check_traffic()
    check_seven_site_intervals()
    check_scattered_prices(args.tables)
    check_insertions(certificate_bank())
