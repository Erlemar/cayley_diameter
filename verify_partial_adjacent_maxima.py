"""Exact farthest circular adjacent distance with prescribed individual labels."""

from functools import lru_cache
from itertools import combinations, permutations
from random import Random

from verify_binary_adjacent_maxima import adjacent_bfs
from wrapped4_general import minimum_lift, outgoing_counts


def defect(order):
    displacement = sum(abs(i - x) for i, x in enumerate(order))
    inversions = sum(x > y for i, x in enumerate(order) for y in order[i + 1:])
    return displacement - inversions


def cross(first, second):
    a, b = sorted(first)
    c, d = sorted(second)
    return a < c < b < d or c < a < d < b


def maximal_defect_diagram(fixed):
    """Test the equality case of the triangular defect bound on the compressed circle."""
    if not fixed:
        return True
    sources, targets = map(set, zip(*fixed))
    if sources & targets:
        return False
    endpoints = sorted(sources | targets)
    index = {v: i for i, v in enumerate(endpoints)}
    changes = sum((v in sources) != (endpoints[i - 1] in sources)
                  for i, v in enumerate(endpoints))
    k = len(fixed)
    return changes == 2 and all((index[b] - index[a]) % (2 * k) == k for a, b in fixed)


def complete_defect(n, prescribed):
    """Minimize footrule minus inversions and return an attaining permutation."""
    outgoing = {i: j for i, j in prescribed if i != j}
    incoming = {j: i for i, j in outgoing.items()}
    forced = tuple(outgoing.items())
    support = outgoing.keys() | incoming.keys()
    endpoints = sorted(outgoing.keys() ^ incoming.keys())
    fixed_through = sum((incoming[i] < i) == (i < outgoing[i])
                        for i in outgoing.keys() & incoming.keys())
    fixed_cross = sum((a < b) == (c < d) and cross((a, b), (c, d))
                      for j, (a, b) in enumerate(forced) for c, d in forced[j + 1:])
    constant = len(support) + fixed_through + 2 * fixed_cross
    weights = {}
    for i in incoming.keys() - outgoing.keys():
        for j in outgoing.keys() - incoming.keys():
            right = i < j
            through = int((incoming[i] < i) == right) + int((j < outgoing[j]) == right)
            crossings = sum((a < b) == right and cross((i, j), (a, b)) for a, b in forced)
            weights[i, j] = through + 2 * crossings

    partner = {}

    @lru_cache(None)
    def matching(left, right):
        if left == right:
            return 0
        best = float("inf")
        x = endpoints[left]
        for middle in range(left + 1, right, 2):
            y = endpoints[middle]
            edge = (x, y) if x in incoming else (y, x)
            if edge not in weights:
                continue
            price = weights[edge] + matching(left + 1, middle) + matching(middle + 1, right)
            if price < best:
                best = price
                partner[left, right] = middle, edge
        return best

    twice = constant + matching(0, len(endpoints))
    assert twice % 2 == 0
    order = list(range(n))
    for i, j in forced:
        order[i] = j
    stack = [(0, len(endpoints))]
    while stack:
        left, right = stack.pop()
        if left < right:
            middle, (i, j) = partner[left, right]
            order[i] = j
            stack.extend(((left + 1, middle), (middle + 1, right)))
    assert all(order[i] == j for i, j in prescribed)
    return twice // 2, tuple(order)


def farthest(n, prescribed):
    """Maximize adjacent distance over all completions and construct one."""
    best, witness = -1, None
    for b in sorted(range(n), key=lambda b: -b * (n - b)):
        area = b * (n - b)
        if area <= best:
            break
        relative = [(i, (j - b) % n) for i, j in prescribed]
        q, order = complete_defect(n, relative)
        if area - q > best:
            best = area - q
            witness = tuple((x + b) % n for x in order)
    return best, witness


def verify_all(n):
    distances = adjacent_bfs(n)
    defects = {board: defect(board) for board in distances}
    full = tuple(range(n))
    calls, smallest_radius = 0, [n * n] * (n + 1)
    parity_radius = [[n * n, n * n] for _ in range(n + 1)]
    for k in range(n + 1):
        for sources in combinations(full, k):
            extrema = {}
            for board, distance in distances.items():
                labels = tuple(board[i] for i in sources)
                q = defects[board]
                row = extrema.setdefault(labels, [q, -1, -1])
                row[0] = min(row[0], q)
                row[1 + distance % 2] = max(row[1 + distance % 2], distance)
            for labels, (wanted_q, even, odd) in extrema.items():
                fixed = tuple(zip(sources, labels))
                q, relative = complete_defect(n, fixed)
                value, x = farthest(n, fixed)
                assert defect(relative) == q == wanted_q
                assert (q == k * (k + 1) // 2) == maximal_defect_diagram(fixed)
                assert distances[x] == value == max(even, odd)
                assert all(x[i] == j for i, j in fixed)
                smallest_radius[k] = min(smallest_radius[k], value)
                parity_radius[k][0] = min(parity_radius[k][0], even)
                parity_radius[k][1] = min(parity_radius[k][1], odd)
                calls += 1
    assert smallest_radius == [minimax(n, k) for k in range(n + 1)]
    for k in range(n - 1):
        radius = smallest_radius[k]
        assert parity_radius[k] == [radius - (radius - p) % 2 for p in (0, 1)]
    return calls


def minimax(n, k):
    if 2 * k <= n:
        return n * n // 4 - k * (k + 1) // 2
    remaining = n - k
    return remaining * (remaining - 1) // 2


def parity_completion(n, fixed, sign):
    """Construct a completion of the requested sign with the minimax Q allowance."""
    if not fixed:
        board = list(range(n))
        if sign:
            board[0], board[1] = 1, 0
        return board

    touched = {v for pair in fixed for v in pair}
    for i in range(n):
        if len(touched) >= len(fixed) + 2:
            break
        touched.add(i)
    sites = sorted(touched)
    index = {v: i for i, v in enumerate(sites)}
    named = {index[i]: index[j] for i, j in fixed}
    start, goal = next(iter(named.items()))
    width = len(sites)
    delta = (goal - start) % width
    direction = 1 if delta <= width - delta else -1
    trip = []
    at = start
    while at != goal:
        other = (at + direction) % width
        named[at], named[other] = named.get(other), named.get(at)
        trip.append((at, other))
        at = other
    assert named[goal] == goal
    reduced = tuple((i - (i > goal), j - (j > goal)) for i, j in named.items()
                    if i != goal and j is not None)
    remainder = parity_completion(width - 1, reduced, sign ^ (len(trip) % 2))
    order = [v + (v >= goal) for v in remainder]
    order.insert(goal, goal)
    for a, b in reversed(trip):
        order[a], order[b] = order[b], order[a]
    result = list(range(n))
    for i, v in enumerate(order):
        result[sites[i]] = sites[v]
    return result


def verify_parity_witnesses():
    rng = Random(537)
    count = 0
    for n in range(4, 63):
        for k in {0, 1, n // 2, n - 2, rng.randrange(n - 1)}:
            fixed = tuple(zip(rng.sample(range(n), k), rng.sample(range(n), k)))
            b = n // 2
            relative = [(i, (j - b) % n) for i, j in fixed]
            for p in (0, 1):
                u = parity_completion(n, relative, p ^ (b * (n - 1) % 2))
                x = tuple((j + b) % n for j in u)
                assert all(x[i] == j for i, j in fixed)
                distance = sum(outgoing_counts(minimum_lift(x)))
                radius = minimax(n, k)
                assert distance % 2 == p and distance >= radius - (radius - p) % 2
                count += 1
    return count


def verify_physical_rounding():
    def four_lower(distance):
        return distance // 3 + distance % 3

    for m in range(6, 201):
        c = m * (m - 1) // 2
        line_radius = (c + 4) // 3
        for n in range(2 * m - 4, 2 * m + 4):
            if n == 2 * m - 4 and m % 3 != 2:
                continue
            radius = minimax(n, n - m)
            for p in (0, 1):
                assert four_lower(radius - (radius - p) % 2) == line_radius - (line_radius - p) % 2
    for n, k, inversions, claimed in ((100, 18, 3, 834), (1000, 55, 32, 83334)):
        c = k * (k + 1) // 2 - inversions
        allowance = 67 * n + (1059 if n % 2 else 1072)
        assert ((n * n // 4 - c) * 45 + allowance) // 135 == claimed
    c = 55 * 56 // 2 - 10
    margin = 45 * (c + 5) - (67 * 1000 + 1046)
    assert margin > 0 and margin * margin > 26 * 26 * c


def verify_half_arcs():
    count = 0
    for n in range(8, 13):
        h = n // 2
        for k in range(1, h + 1):
            for sites in combinations(range(h), k):
                for ranks in permutations(range(h), k):
                    c = k + sum(a < b for i, a in enumerate(ranks) for b in ranks[i + 1:])
                    fixed = list(zip(sites, ranks))
                    distance, x = farthest(n, fixed)
                    assert distance == n * n // 4 - c
                    assert all(x[i] == t for i, t in fixed)
                    for b in range(n):
                        relative = [(i, (j - b) % n) for i, j in fixed]
                        q, _ = complete_defect(n, relative)
                        d = h - min(b, n - b)
                        assert q >= c - d * d
                    count += 1
    return count


def verify_fixed_semicircles():
    count = 0
    for n in range(3, 13):
        h = n // 2
        for k in range(h + 1):
            for sites in combinations(range(n), k):
                fits = any(all((v - j) % n < h for v in sites) for j in range(n))
                radius, _ = farthest(n, tuple((v, v) for v in sites))
                assert (radius == minimax(n, k)) == fits
                count += 1
    return count


def block_maximum(n, k, offset):
    """An increasing block of length k <= n/2, with any translation."""
    h = n // 2
    e = min(offset % n, (-offset) % n)
    b = max(e, min(h, n - k - e))
    s = min(k, b - e)
    return b * (n - b) - k * s + s * (s - 1) // 2


def verify_blocks():
    checked = 0
    for n in range(3, 13):
        for k in range(1, n // 2 + 1):
            for e in range(n):
                fixed = tuple((i, (e + i) % n) for i in range(k))
                assert farthest(n, fixed)[0] == block_maximum(n, k, e)
                for b in range(n):
                    s = min(k, (e - b) % n, (b - e) % n)
                    relative = tuple((i, (j - b) % n) for i, j in fixed)
                    q, _ = complete_defect(n, relative)
                    assert q == k * s - s * (s - 1) // 2
                checked += 1
    rng = Random(531)
    for _ in range(250):
        n = rng.randrange(4, 75)
        k = rng.randrange(1, n // 2 + 1)
        e = rng.randrange(n // 2 - k + 1) * rng.choice((-1, 1))
        y = list(range(k))
        rng.shuffle(y)
        fixed = tuple((i, (e + v) % n) for i, v in enumerate(y))
        inversions = sum(v > w for i, v in enumerate(y) for w in y[i + 1:])
        distance, x = farthest(n, fixed)
        assert distance == n * n // 4 - k * (k + 1) // 2 + inversions
        assert sum(outgoing_counts(minimum_lift(x))) == distance
        checked += 1
    return checked


def verify_large():
    rng = Random(529)
    count = 0
    for n in (7, 12, 21, 33, 64):
        for _ in range(35):
            k = rng.randrange(n + 1)
            fixed = tuple(zip(rng.sample(range(n), k), rng.sample(range(n), k)))
            distance, x = farthest(n, fixed)
            assert all(x[i] == j for i, j in fixed)
            assert sum(outgoing_counts(minimum_lift(x))) == distance
            if n <= 12:
                free = sorted(set(range(n)) - {i for i, _ in fixed})
                if len(free) <= 6:
                    labels = [x[i] for i in free]
                    for order in permutations(labels):
                        y = list(x)
                        for i, j in zip(free, order):
                            y[i] = j
                        assert sum(outgoing_counts(minimum_lift(y))) <= distance
            count += 1
    return count


if __name__ == "__main__":
    cases = sum(verify_all(n) for n in range(3, 8))
    print(f"All {cases:,} partial placements at sizes 3 through 7 passed BFS, defect minima and minimax.")
    print(f"Checked {verify_large()} larger extremizers through 64 sites.")
    print(f"Checked {verify_blocks()} interval families, including all offsets through 12 sites.")
    print(f"Constructed {verify_parity_witnesses()} prescribed-parity minimax witnesses.")
    verify_physical_rounding()
    print(f"Checked all rotations of {verify_half_arcs():,} scattered half-arc prescriptions.")
    print(f"Checked the semicircle equality criterion for {verify_fixed_semicircles():,} fixed-site sets.")
