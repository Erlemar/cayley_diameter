"""Count and replay minimum adjacent lifts of a rotation with a three-divisible arc."""

from itertools import combinations
from math import comb

from wrapped4_bridge import apply_affine
from wrapped4_perfect_binary import uniform_word


def obstructed_lifts(p, q):
    if q % 3:
        if p % 3:
            raise ValueError("A three-divisible arc is required")
        return obstructed_lifts(q, p)
    if p % 3:
        total = 0
        for k in range(q//2 + 1):
            nonmultiples = q - k
            subsets = q*comb(nonmultiples, k)//nonmultiples
            for doubles in range(nonmultiples + 1):
                left = p - nonmultiples - doubles
                if left >= 0 and left % 3 == 0:
                    total += subsets*comb(nonmultiples, doubles)*comb(q + left//3 - 1, q-1)
        count, remainder = divmod((p+q)*total, q)
        assert remainder == 0
        return count
    total = 0
    for r in range((max(p, q) + 1) // 2, min(p, q) + 1):
        named_runs = (p + q) * comb(r, p - r) * comb(r, q - r)
        count, remainder = divmod(named_runs, r)
        assert remainder == 0
        total += count
    return total


def verify():
    records = words = turns = 0
    for n in range(9, 19):
        for q in range(3, n, 3):
            p = n - q
            bad = 0
            identity = list(range(n))
            for indices in combinations(identity, p):
                sites = set(indices)
                positive = [i in sites for i in identity]
                triple = any(positive[i] == positive[(i+1) % n] == positive[(i+2) % n]
                             for i in identity)
                if p % 3:
                    zeros = [i for i in identity if not positive[i]]
                    gaps = [(after-before-1) % n for before, after in zip(zeros, zeros[1:] + zeros[:1])]
                    obstructed = all(gaps[k] % 3 or gaps[k-1] % 3 for k in range(q))
                else:
                    obstructed = not triple
                bad += obstructed
                records += 1
                if n <= 12:
                    lift = [i + q if positive[i] else i - p for i in identity]
                    word = uniform_word(positive, q)
                    assert len(word) == p*q//3 + 2*obstructed
                    assert apply_affine(lift, word) == identity
                    words += 1
                    turns += len(word)
            assert bad == obstructed_lifts(p, q)
    assert obstructed_lifts(6, 6) == 174
    print(f"{records:,} labeled lifts counted, {words:,} fixed-lift words and {turns:,} turns replayed.")
    for h in (6, 9, 12, 18, 186):
        bad, total = obstructed_lifts(h, h), comb(2*h, h)
        print(f"Half-turn on {2*h} sites, {bad/total:.10g} of minimum lifts require two extra turns.")


if __name__ == "__main__":
    verify()
