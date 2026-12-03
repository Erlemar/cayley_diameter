"""Check the farthest labeled permutation with a prescribed image of a set of sites."""

from collections import deque
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts


def rotate(mask, b, n):
    return ((mask << b) | (mask >> (n - b))) & ((1 << n) - 1)


def extremum(n, source, target):
    """Return the adjacent maximum and one rotation realizing the optimal price."""
    return max((b * (n - b) - (rotate(source, b, n) & ~target).bit_count(), b)
               for b in range(n))


def witness(n, source, target, b):
    """Pair successive opposite colors in the symmetric difference, then rotate."""
    relative = rotate(target, n - b, n)
    sites = [i for i in range(n) if (source ^ relative) >> i & 1]
    stack = []
    order = list(range(n))
    for i in sites:
        if stack and ((source >> stack[-1]) ^ (source >> i)) & 1:
            j = stack.pop()
            order[i], order[j] = j, i
        else:
            stack.append(i)
    assert not stack
    x = tuple((v + b) % n for v in order)
    assert sum(1 << x[i] for i in range(n) if source >> i & 1) == target
    return x


def adjacent_bfs(n):
    identity = tuple(range(n))
    distance = {identity: 0}
    queue = deque([identity])
    while queue:
        x = queue.popleft()
        for i in range(n):
            j = (i + 1) % n
            y = list(x)
            y[i], y[j] = y[j], y[i]
            y = tuple(y)
            if y not in distance:
                distance[y] = distance[x] + 1
                queue.append(y)
    return distance


def check_small(n):
    # The image of each mask is built from that of the mask with one bit removed.
    distances = adjacent_bfs(n)
    size = 1 << n
    lowbit = [(mask & -mask).bit_length() - 1 for mask in range(size)]
    parent = [mask & (mask - 1) for mask in range(size)]
    image = [0] * size
    best = [[[-1, -1] for _ in range(size)] for _ in range(size)]
    for x, d in distances.items():
        bits = [1 << j for j in x]
        for mask in range(size):
            if mask:
                image[mask] = image[parent[mask]] | bits[lowbit[mask]]
            row = best[mask][image[mask]]
            if d > row[d % 2]:
                row[d % 2] = d
    cases = 0
    for a in range(size):
        for s, row in enumerate(best[a]):
            if s.bit_count() != a.bit_count():
                continue
            m, b = extremum(n, a, s)
            assert row[m % 2] == m and row[1 - m % 2] == m - 1
            assert distances[witness(n, a, s, b)] == m
            cases += 1
    return len(distances), cases


def interval_formula(n, mask, target):
    centers = {n // 2, (n + 1) // 2}
    return n*n//4 - min((rotate(mask, c, n) & ~target).bit_count() for c in centers)


def check_large():
    rng = Random(20261123)
    count = 0
    for n in range(9, 121):
        for trial in range(10):
            k = rng.randrange(n + 1)
            origin = rng.randrange(n)
            if trial % 2:
                a = rotate((1 << k) - 1, origin, n)
            else:
                a = sum(1 << i for i in rng.sample(range(n), k))
            s = sum(1 << i for i in rng.sample(range(n), k))
            m, b = extremum(n, a, s)
            x = witness(n, a, s, b)
            assert sum(outgoing_counts(minimum_lift(x))) == m
            if trial % 2:
                assert interval_formula(n, a, s) == m
            count += 1
    return count


if __name__ == "__main__":
    results = [check_small(n) for n in range(4, 9)]
    print(f"Independent adjacent BFS checked {sum(r[0] for r in results):,} permutations "
          f"and both parity maxima for {sum(r[1] for r in results):,} pairs of masks.")
    print(f"Constructed and checked {check_large():,} further extremizers through 120 sites.")
