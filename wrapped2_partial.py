"""Place any k ordered labels in the first k sites by cyclic adjacent swaps.

Labels are zero based and every unmarked site is None. A letter i exchanges
the entries at sites i and (i+1) mod n. Blank tokens retain their cyclic order.
"""

from collections import deque
from random import Random


def area(n):
    return n*n//4


def choose_bands(configuration, k, cut):
    n = len(configuration)
    chart = [configuration[(cut+j) % n] for j in range(n)]
    marked = [(j, label) for j, label in enumerate(chart) if label is not None]
    scores = [j-label for j, label in marked]
    selected = sorted(range(k), key=scores.__getitem__, reverse=True)[:cut]
    high = {marked[i][1] for i in selected}
    categories = [1 if a is None else 2 if a in high else 0 for a in chart]
    last = [a for _, a in marked if a in high] + [a for _, a in marked if a not in high]
    def inversions(seq):
        return sum(a>b for j,b in enumerate(seq) for a in seq[:j])
    return inversions(categories) + inversions(last), sorted(high)


def insertions(configuration, k):
    """Return chart origin, source and destination of each stable insertion."""
    n = len(configuration)
    if not 0 <= k <= n or sorted(a for a in configuration if a is not None) != list(range(k)):
        raise ValueError("Use each marked label once and None at all other sites.")
    if n <= 1 or k == 0:
        return []
    candidates = []
    for cut in {k//2, (k+1)//2}:
        cost, high = choose_bands(configuration, k, cut)
        candidates.append((cost, cut, high))
    cost, cut, high = min(candidates)
    low = sorted(set(range(k)) - set(high))
    chart = list(configuration[cut:]) + list(configuration[:cut])
    steps = []

    def place(origin, label, destination):
        source = chart.index(label)
        if source != destination:
            steps.append((origin, source, destination))
            chart.insert(destination, chart.pop(source))

    for j, label in enumerate(low):
        place(cut, label, j)
    for j in reversed(range(len(high))):
        place(cut, high[j], n-cut+j)

    chart = chart[-cut:] + chart[:-cut] if cut else chart
    moving = reversed(high) if len(high) <= len(low) else low
    for label in moving:
        place(0, label, label)
    assert chart == list(range(k)) + [None]*(n-k)
    assert sum(abs(a-b) for _, a, b in steps) == cost <= area(n)-area(n-k)
    assert len(steps) <= k+k//2
    return steps


def adjacent_word(configuration, k):
    """Physical starting edges, zero based, in sorting order."""
    n = len(configuration)
    word = []
    for origin, a, b in insertions(configuration, k):
        edges = range(a, b) if a < b else range(a-1, b-1, -1)
        word.extend((origin+j) % n for j in edges)
    return word


def four_word(configuration, k):
    """Signed one-based cyclic four-window starts, preserving blank cyclic order."""
    from wrapped4_general import insert_left, undo
    n = len(configuration)
    if n < 6:
        raise ValueError("Four-window insertion requires at least six sites.")
    word = []
    for origin, a, b in insertions(configuration, k):
        steps = insert_left(origin+min(a,b), abs(b-a), n)
        word.extend(steps if a > b else undo(steps))
    assert 3*len(word) <= area(n)-area(n-k)+14*(k+k//2)
    return word


def exact_small(n,k):
    origin = tuple(range(k))+(None,)*(n-k)
    distances = {origin:0}
    queue = deque([origin])
    while queue:
        p = queue.popleft()
        for i in range(n):
            j = (i+1) % n
            if p[i] == p[j]:
                continue
            q = list(p)
            q[i],q[j] = q[j],q[i]
            q = tuple(q)
            if q not in distances:
                distances[q] = distances[p]+1
                queue.append(q)
    return distances


def verify():
    from wrapped4_growth import rotate
    totals = [0,0]
    for n in range(2,9):
        for k in range(1,n+1):
            distances = exact_small(n,k)
            assert max(distances.values()) == area(n)-area(n-k)
            far = tuple((a-n//2)%n if (a-n//2)%n < k else None for a in range(n))
            assert distances[far] == max(distances.values())
            for p,d in distances.items():
                assert d <= len(adjacent_word(p,k))
                totals[0] += 1
    rng = Random(195230)
    for n in range(9,100):
        for _ in range(16):
            k = rng.randrange(1,n+1)
            p = list(range(k)) + [None]*(n-k)
            rng.shuffle(p)
            edges = adjacent_word(p,k)
            # Distinguish the blanks to verify that the two physical words
            # have exactly the same action on all labels.
            q = list(range(n))
            for i in edges:
                j = (i+1) % n
                q[i], q[j] = q[j], q[i]
            r = list(range(n))
            for move in four_word(p, k):
                rotate(r, move)
            r = [value % n for value in r]
            assert q == r and [p[i] for i in r] == list(range(k)) + [None]*(n-k)
            totals[1] += 1
    print(f"{totals[0]:,} exact small placement distances and {totals[1]:,} larger sorting words checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
