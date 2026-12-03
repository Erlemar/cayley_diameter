"""Check the finite outer-width and cut-overrun estimates for triple-sized gaps."""
from collections import Counter
from functools import cache
from itertools import combinations
from random import Random

from verify_period_two import allowance
from verify_rank_shift_gaps import layout
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_growth import all_cut_bounds, envelope, inflate_word, inflated_permutation
from wrapped4_paired_blocks import replay
from wrapped4_runs import rectangle


def reflected_rectangle(s, u):
    if s >= u:
        return rectangle(s, u, 0)
    return [-(1 if x > 0 else -1)*(s+u-abs(x)-2) for x in rectangle(u, s, 0)]


@cache
def base_price(m, b, k):
    word = rectangle(m-b-k, b+k, 0)
    bounds = all_cut_bounds(envelope(m, word))
    overrun = sum(max(0, right-i-b) for i, (_, right) in enumerate(bounds))
    return len(word), overrun


def classify(m, n, k, b):
    cap = (n*n//4+4)//3
    degree = b*(n-b)-k*(m-k)
    tail = n*k*(m-k-b)//m
    limit = cap-(cap-degree) % 2
    excess = min(allowance(b)+allowance(n-b), (16*n+204)//9)
    if degree+2*tail+excess < 3*(limit+2):
        return 'two bands'
    packets = (n-m)//3
    length, overrun = base_price(m, b, k)
    if length+packets*b+2*(packets*overrun//m) <= cap:
        return 'enlarged rotation'
    return 'individual gaps'


def detailed(m, n, k, b):
    packets = (n-m)//3
    total = 0
    for bars in combinations(range(packets+m-1), m-1):
        gaps = tuple(3*(v-u-1) for u, v in zip((-1,)+bars, bars+(packets+m-1,)))
        if any(gaps > gaps[j:]+gaps[:j] for j in range(1, m)):
            continue
        order, _ = layout(gaps, k)
        p = [(v+b) % n for v in order]
        w = minimum_lift(p)
        adjacent = sum(outgoing_counts(w))
        c = max(v-i for i, v in enumerate(w))
        cap = (n*n//4+4)//3
        limit = cap-(cap-adjacent) % 2
        excess = min(allowance(c)+allowance(n-c-1), (16*n+204)//9)
        assert adjacent+excess < 3*(limit+2)
        total += 1
    return total


def verify():
    for s in (1, 2, 4, 5):
        for u in (1, 2, 4, 5):
            if s+u < 5:
                continue
            word = reflected_rectangle(s, u)
            perm = [(i+u) % (s+u) for i in range(s+u)]
            assert replay(perm, word, False) == list(range(s+u))
            final = envelope(s+u, word)
            excess = sum(max(0, 1+max(final[:j])-u-j) for j in range(1, s+1))
            assert excess <= 6 and 3*len(word)-s*u <= 10
    counts = Counter()
    exceptions = []
    for m in range(7, 50):
        for n in range(2*m, 2*m+50):
            if (n-m) % 3:
                continue
            for k in range(1, m):
                for b in range(m-k):
                    method = classify(m, n, k, b)
                    counts[method] += 1
                    if method == 'individual gaps':
                        exceptions.append((m, n, k, b))
    assert exceptions == [(12, 24, 8, 0), (15, 30, 9, 1)]
    assert [detailed(*row) for row in exceptions] == [116, 776]
    rng = Random(211126)
    for _ in range(24):
        m = rng.randrange(7, 45)
        k = rng.randrange(1, m)
        b = rng.randrange(m-k)
        old = rectangle(m-b-k, b+k, 0)
        cuts = [(rng.randrange(m), 1) for _ in range(rng.randint(1, 5))]
        def score(shift):
            moves = list(shifted(old, shift, m))
            bounds = all_cut_bounds(envelope(m, moves))
            return sum(max(0, bounds[d][1]-d-b) for d, _ in cuts), moves
        best, word = min(score(j) for j in range(m))
        _, overrun = base_price(m, b, k)
        assert best <= len(cuts)*overrun//m
        enlarged = inflate_word(m, b, word, cuts)
        p = [(i+b+k) % m for i in range(m)]
        new = inflated_permutation(p, b, cuts)
        assert replay(new, enlarged, True) == list(range(len(new)))
        assert len(enlarged) == len(word)+b*len(cuts)+2*best
    print(dict(counts), 'plus 892 gap necklaces and 24 enlarged sorting words.')


if __name__ == '__main__':
    verify()
