"""Travel of nearly complete displacement lists and the gap below a reflection."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from verify_reflection_triple_bound import inversions
from verify_fixed_label_bound import q_value
from wrapped4_general import minimum_lift, outgoing_counts


def records(n, missing):
    """Each list uses every residue once, removes distinct holes and adds extras."""
    extras = defaultdict(list)
    for u in combinations_with_replacement(range(n), missing):
        extras[sum(u)%n].append((u, frozenset(u)))
    for holes in combinations(range(n), missing):
        for u, support in extras[sum(holes)%n]:
            if support.isdisjoint(holes):
                yield holes, u


def travels(n, holes, extras):
    norm = [min(i, n-i) for i in range(n)]
    base = sum(norm)
    return [base + sum(norm[(i+t)%n] for i in extras) - sum(norm[(i+t)%n] for i in holes)
            for t in range(n)]


def small_controls():
    count = 0
    for n in (3, 5, 7):
        h = n//2
        actual = defaultdict(set)
        for p in permutations(range(n)):
            multiplicity = Counter((v-i)%n for i, v in enumerate(p))
            holes = tuple(i for i in range(n) if not multiplicity[i])
            u = tuple(i for i in range(n) for _ in range(multiplicity[i]-1))
            actual[len(holes)].add((holes, u))
            count += 1
        for e in range(n):
            found = set(records(n, e))
            assert found == actual[e]
            if not found:
                continue
            values = [travels(n, holes, u)[0] for holes, u in found]
            k = e//2
            if e%2:
                assert max(values) <= h*(h+1)+k*n
            else:
                assert max(values) == h*(h+1)+2*k*h-k*k
                assert min(values) == h*(h+1)-2*k*h+k*(k-1)
    return count


def doubled_seam_controls():
    # Normalize the value at site zero, then restore every destination phase.
    for n in (3, 5, 7, 9, 11):
        h = n//2
        full = (1<<n)-1
        w = [0]*n
        boards = nonidentity = 0
        def extend(i, unused, unused_sums):
            nonlocal boards, nonidentity
            if i == n:
                if w == list(range(n)):
                    boards += n
                    return
                halves = {frozenset((j+k)%n for k in range(h)) for j in range(n)}
                assert all(frozenset(w[i] for i in half) not in halves for half in halves)
                p = tuple(-x%n for x in w)
                gap = q_value(p)-h
                costs = [inversions([(w[(k+j)%n]-w[k])%n for j in range(n)]) for k in range(n)]
                assert min(costs) >= h+1 and sum(costs) == 3*n*gap
                assert gap >= (h+3)//3
                for t in range(n):
                    rotated = [(x+t)%n for x in w]
                    assert sum(outgoing_counts(minimum_lift(rotated))) >= h+1
                    opposite = [(x+t)%n for x in p]
                    assert sum(outgoing_counts(minimum_lift(opposite))) == h*h-gap
                    boards += 1
                    nonidentity += 1
                return
            free = unused
            while free:
                bit = free & -free
                free ^= bit
                v = bit.bit_length()-1
                total = 1<<((i+v)%n)
                if total & unused_sums:
                    w[i] = v
                    extend(i+1, unused^bit, unused_sums^total)
        extend(1, full^1, full^1)
        print("Sum-complete boards", n, boards, "nonrotations", nonidentity, flush=True)


def histogram_census():
    n = 21
    expected = {
        0: ((1,), 110, 110, 21),
        2: ((1785, 21, 63, 105, 126), 90, 129, 17),
        3: ((50568, 1890, 3570, 4200, 6216, 3654, 840), 89, 131, 15),
    }
    for e, (distribution, lower, upper, consecutive) in expected.items():
        counts = Counter()
        lo, hi, guaranteed = 210, 0, n
        for holes, extras in records(n, e):
            values = travels(n, holes, extras)
            lo, hi = min(lo, min(values)), max(hi, max(values))
            bad = [t for t, travel in enumerate(values) if travel >= 124]
            counts[len(bad)] += 1
            if bad:
                gap = max((v-u-1)%n for u, v in zip(bad, bad[1:]+bad[:1]))
                guaranteed = min(guaranteed, gap)
        assert counts == dict(enumerate(distribution)) and (lo, hi, guaranteed) == (lower, upper, consecutive)
        print("Missing", e, "histograms", sum(counts.values()), "travel range", (lo, hi),
              "odd phases above 123", sorted(counts.items()), "consecutive within cap", guaranteed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Direct labeled controls", small_controls())
    histogram_census()
    doubled_seam_controls()
