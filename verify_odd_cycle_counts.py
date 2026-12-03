"""Independent geometric counts for seven odd cycles on 21 sites and travel at least 144."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, factorial


N = 21
FULL = (1 << N) - 1
LENGTHS = (3, 5, 7)


def stars():
    """Catalog short tours by smallest antipodal coordinate, support and backward length."""
    tours = [[defaultdict(int) for _ in LENGTHS] for _ in range(N)]

    def steps(start, last, mask, length, forward, backward):
        if length in LENGTHS:
            gap = (start - last) % N
            positive = forward + (gap if gap % 2 else 0)
            negative = backward + (0 if gap % 2 else N - gap)
            if negative <= 2 and positive - negative == N:
                # Its reverse has winding -1 and the same circular travel.
                tours[start][LENGTHS.index(length)][mask, negative] += 2
        if length == max(LENGTHS):
            return
        for site in range(start + 1, N):
            if mask & (1 << site):
                continue
            gap = (site - last) % N
            positive = forward + (gap if gap % 2 else 0)
            negative = backward + (0 if gap % 2 else N - gap)
            if positive <= N + 2 and negative <= 2:
                steps(start, site, mask | (1 << site), length + 1, positive, negative)

    for start in range(N):
        steps(start, start, 1 << start, 1, 0, 0)
    return [[[(mask, loss, count) for (mask, loss), count in collection.items()]
             for collection in row] for row in tours]


def odd_tour_counter():
    tours = stars()

    @lru_cache(None)
    def fill(free, fixed, fives, sevens, budget):
        if free == 0:
            return int(fixed == fives == sevens == 0)
        first_bit = free & -free
        first = first_bit.bit_length() - 1
        total = fill(free ^ first_bit, fixed - 1, fives, sevens, budget) if fixed else 0
        threes = (free.bit_count() - fixed - 5*fives - 7*sevens) // 3
        for index, remaining in enumerate((threes, fives, sevens)):
            if remaining == 0:
                continue
            for mask, loss, weight in tours[first][index]:
                if loss <= budget and free & mask == mask:
                    total += weight * fill(free ^ mask, fixed, fives - (index == 1),
                                           sevens - (index == 2), budget - loss)
        return total

    return fill


def geometric_counts():
    fill = odd_tour_counter()
    labeled = 0
    for even in (4, 9, 10):
        boundary = (0, 10, 20, 9) if even == 4 else (0, even)
        free = FULL ^ sum(1 << ((-2 * x) % N) for x in boundary)
        for fixed in range(1, 4):
            for fives, sevens in ((0, 0), (1, 0), (0, 1), (2, 0)):
                threes = 7 - fixed - fives - sevens
                if fixed + 3*threes + 5*fives + 7*sevens != free.bit_count():
                    continue
                count = fill(free, fixed, fives, sevens, 2 if even == 10 else 0)
                weight = 42 if even == 4 else 21
                print(even, fixed, fives, sevens, count, count*weight, flush=True)
                labeled += count * weight

    # Three disjoint length-ten swaps are three disjoint unit edges in these coordinates.
    orbits = Counter()
    for starts in combinations(range(N), 3):
        sites = set(starts) | {(i + 1) % N for i in starts}
        if len(sites) != 6:
            continue
        representative = min(sum(1 << ((direction*i + shift) % N) for i in sites)
                             for direction in (-1, 1) for shift in range(N))
        orbits[representative] += 1
    ext = sum(weight * fill(FULL ^ sites, 3, 0, 0, 0) for sites, weight in orbits.items())
    assert (sum(orbits.values()), len(orbits), ext) == (952, 27, 1276441600)
    assert labeled + ext == 277669022848
    print('Three swaps', ext, 'all labeled high-travel boards', labeled + ext)


@lru_cache(None)
def cycle_counts(n, odd_cycles, sign):
    """Choose the cycle through the smallest site on each successive complement."""
    if odd_cycles < 0:
        return 0
    if n == 0:
        return int(odd_cycles == 0 and sign == 0)
    return sum(comb(n - 1, size - 1) * factorial(size - 1) *
               cycle_counts(n - size, odd_cycles - size % 2, sign ^ ((size - 1) % 2))
               for size in range(1, n + 1))


if __name__ == '__main__':
    geometric_counts()
    total = sum(cycle_counts(N, o, 1) for o in range(7, N+1, 2))
    assert total == 94839595291290780
    print('Odd boards with at least seven odd cycles', total)
