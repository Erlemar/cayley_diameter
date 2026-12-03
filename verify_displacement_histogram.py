"""Check the lower bounds on the adjacent deficit from displacement counts."""

from collections import Counter
from itertools import permutations
from random import Random

from verify_guarded_charts import defect, recut


def counts(p):
    n = len(p)
    return Counter((v-i) % n for i, v in enumerate(p))


def twice_defect_bound(n, frequencies, offset):
    result = 0
    for s, frequency in frequencies.items():
        a = min((s-offset) % n, (offset-s) % n)
        if a:
            pieces = (n+a-1)//a
            base, extra = divmod(frequency, pieces)
            result += pieces*base*base+extra*(2*base+1)
    return result


def inspect(p):
    n = len(p)
    histogram = counts(p)
    q = defect(p)
    bound = twice_defect_bound(n, histogram, 0)
    assert bound <= 2*q
    total = 0
    for s, size in histogram.items():
        for t in histogram:
            if s >= t:
                continue
            delta = min(t-s, n-t+s)
            small = min(size, histogram[t])
            assert bound*(n+delta) >= small*small*delta
            total += 1
    return total


if __name__ == '__main__':
    rng = Random(8831)
    tested = pairs = 0
    for n in range(2, 9):
        for p in permutations(range(n)):
            tested += 1
            pairs += inspect(p)
    for _ in range(1250):
        n = rng.randrange(15, 91)
        shift = rng.randrange(n)
        p = list(range(n))
        rng.shuffle(p)
        if rng.randrange(2):
            p = [(j+shift) % n for j in range(n)]
            for _ in range(rng.randrange(n//2)):
                a, b = rng.sample(range(n), 2)
                p[a], p[b] = p[b], p[a]
        tested += 1
        pairs += inspect(recut(p, rng.randrange(n)))
    print(f'{tested} diagrams, {pairs} distinct pairs of displacement classes')
    for n, size, separation in ((372, 124, 37), (1000, 334, 34), (1000, 500, 15)):
        assert 9*size*size*separation >= 2*(n+separation)*(16*n+204)
    print('finite thresholds checked at 372 and 1000 sites')
