"""Count dihedral conjugation and inversion stabilizers on an odd circle."""
from itertools import combinations, permutations
from math import factorial, isqrt, prod
from collections import Counter, deque
from pathlib import Path


def pairings(blocks, single, pair):
    """An unpaired block has weight single, a pair of exchanged blocks has weight pair."""
    return sum(factorial(blocks) // (2**t * factorial(t) * factorial(blocks - 2*t))
               * single**(blocks - 2*t) * pair**t for t in range(blocks//2 + 1))


def stabilizers(n, signed):
    """Return ordinary stabilizers and the additional identity/axis reversers."""
    h = n//2
    sign = -1 if signed else 1
    axis_sign = sign**h
    involutions = pairings(n, 1, sign)
    pure_axis = pairings(h, 1 + sign, 2)
    # The five intersections with the union of all nonidentity rotations.
    rotating = ordinary_axis = pure_rotating = reversed_rotating = pure_both = 0
    primes = [p for p in range(3, n + 1, 2) if n % p == 0 and
              all(p % d for d in range(2, isqrt(p) + 1))]
    for length in range(1, len(primes) + 1):
        for subset in combinations(primes, length):
            m = prod(subset)
            b = n//m
            free = (b - 1)//2
            coeff = (-1)**(length - 1)
            rotating += coeff * (0 if signed and b > 1 else factorial(b)*m**b)
            ordinary_axis += coeff * (0 if signed and free else factorial(free)*(2*m)**free)
            pure_rotating += coeff * pairings(b, 1, m*sign)
            reversed_rotating += coeff * axis_sign * pairings(b, m*sign**((m-1)//2), m*sign)
            pure_both += coeff * pairings(free, 1 + m*sign, 2*m)
    full_axis = 0 if signed else 2**h * factorial(h)
    ordinary = rotating + n*(full_axis - ordinary_axis)
    axis_without_rotation = pure_axis - pure_both
    pure_new = involutions - pure_rotating - n*axis_without_rotation
    per_axis_new = axis_sign*involutions - reversed_rotating - axis_without_rotation
    return ordinary, pure_new, n*per_axis_new


def shifted_involution_count(n, signed):
    """Count the union of all rotations of involutions on an odd circle."""
    sign = -1 if signed else 1
    exact = {}
    for d in range(n, 0, -1):
        if n % d:
            continue
        count = pairings(n//d, d*sign**((d-1)//2), d*sign)
        exact[d] = count-sum(v for order,v in exact.items() if order % d == 0)
    return sum((n//d)*v for d,v in exact.items())


def check_shift_counts():
    for n in (3,5,7,9):
        actual = {}
        for p in permutations(range(n)):
            if all(p[v] == i for i,v in enumerate(p)):
                sign = (-1)**sum(i < v for i,v in enumerate(p))
                for shift in range(n):
                    actual[tuple((v+shift) % n for v in p)] = sign
        assert (len(actual),sum(actual.values())) == tuple(shifted_involution_count(n,s) for s in (False,True))
    total, signed = (shifted_involution_count(21,s) for s in (False,True))
    assert (total,signed) == (2519005821024,-79897272252)
    print('21-site shifted involutions', total, 'even', (total+signed)//2, 'odd', (total-signed)//2)


def brute(n):
    """Independent labeled enumeration for ordinary, pure-only, and axis-only boards."""
    total = [0]*3
    signed = [0]*3
    for p in permutations(range(n)):
        ordinary = (any(p[a] == (p[0]+a)%n and all(p[(i+a)%n] == (v+a)%n for i,v in enumerate(p))
                        for a in range(1,n)) or
                    any(p[a] == (a-p[0])%n and all(p[(a-i)%n] == (a-v)%n for i,v in enumerate(p))
                        for a in range(n)))
        if ordinary:
            group = 0
        elif all(p[v] == i for i,v in enumerate(p)):
            group = 1
        elif any(p[(a-p[0])%n] == a and all(p[(a-v)%n] == (a-i)%n for i,v in enumerate(p))
                 for a in range(n)):
            group = 2
        else:
            continue
        inversions = sum(u > v for j,u in enumerate(p) for v in p[j+1:])
        total[group] += 1
        signed[group] += (-1)**inversions
    return tuple(total), tuple(signed)


def check_adjacent_maxima(n):
    """Independent distances in the full circular adjacent-swap graph, including wraparound."""
    start = tuple(range(n))
    seen = {start}
    queue = deque([(start, 0)])
    maxima = [0]*(n//2 + 1)
    by_rank = [0]*n
    max_travel_by_type = {}
    while queue:
        p, distance = queue.popleft()
        remaining = set(range(n))
        lengths = []
        while remaining:
            i = next(iter(remaining))
            size = 0
            while i in remaining:
                remaining.remove(i)
                size += 1
                i = p[i]
            lengths.append(size)
        rank = n - len(lengths)
        cycle_type = tuple(sorted(lengths))
        travel = sum(min((v-i)%n, (i-v)%n) for i,v in enumerate(p))
        max_travel_by_type[cycle_type] = max(max_travel_by_type.get(cycle_type, 0), travel)
        by_rank[rank] = max(by_rank[rank], distance)
        if all(p[v] == i for i,v in enumerate(p)):
            k = sum(i < v for i,v in enumerate(p))
            maxima[k] = max(maxima[k], distance)
        for i in range(n):
            j = (i + 1)%n
            next_board = list(p)
            next_board[i],next_board[j] = p[j],p[i]
            neighbor = tuple(next_board)
            if neighbor not in seen:
                seen.add(neighbor)
                queue.append((neighbor, distance + 1))
    assert len(seen) == factorial(n)
    for lengths, maximum in max_travel_by_type.items():
        predicted = sum(n*(s//2) if s%2 else s*(n//2) - (2 - n%2)*(s//2 - 1)
                        for s in lengths)
        assert maximum == predicted, (n, lengths, maximum, predicted)
    assert maxima == [k*(2*(n//2) - k) for k in range(n//2 + 1)]
    if n%2:
        h = n//2
        assert all(v <= h*(h-1)+k for k,v in enumerate(by_rank))
        assert all(by_rank[k] == h*(h-1)+k for k in range(h-1,n))
    print('Circular adjacent maxima', n, maxima, 'exact travel maxima', len(max_travel_by_type))


def audit_reflection_words(path):
    """Replay each literal word after all rotations, reflections and inversions."""
    n = 21
    identity = tuple(range(n))
    seen = set()
    lengths = Counter()
    for line in Path(path).read_text().splitlines():
        values = tuple(map(int, line.split()))
        p, size, moves = values[:n], values[n], values[n+1:]
        assert sorted(p) == list(identity) and p not in seen
        assert size == len(moves) <= 37 and size % 2 and all(1 <= abs(v) <= n for v in moves)
        q = tuple((9-v) % n for v in p)
        assert all(q[q[i]] == i for i in identity)
        seen.add(p)
        lengths[size] += 1
        for flip in (False, True):
            for shift in identity:
                sites = [(shift+(-i if flip else i)) % n for i in identity]
                board = list(identity)
                for i, v in enumerate(p):
                    board[sites[i]] = sites[v]
                translated = []
                for v in moves:
                    i = abs(v)-1
                    j = (shift-i-3 if flip else shift+i) % n
                    translated.append((j+1) * (-1 if (v<0) != flip else 1))
                for invert in (False, True):
                    actual = [board.index(i) for i in identity] if invert else board.copy()
                    word = [-v for v in reversed(translated)] if invert else translated
                    for v in word:
                        block = [(abs(v)-1+j) % n for j in range(4)]
                        vals = [actual[i] for i in block]
                        for j, i in enumerate(block):
                            actual[i] = vals[(j+(1 if v>0 else -1)) % 4]
                    assert tuple(actual) == identity
    print('Reflection-reversal word lengths', sorted(lengths.items()), 'replays', 84*len(seen))
    return lengths


def main():
    for n in range(4,10):
        check_adjacent_maxima(n)
    for n in (5,7,9):
        expected = stabilizers(n,False), stabilizers(n,True)
        assert brute(n) == expected
        print('Small cycle', n, 'ordinary, pure-only, axis-only', *expected)
    total = stabilizers(21,False)
    signed = stabilizers(21,True)
    assert total == (78044712228, 119933347170, 2518986117270)
    assert sum(total) == 2716964176668
    even, odd = ((sum(total) + s*sum(signed))//2 for s in (1,-1))
    assert (even,odd) == (1316630513688,1400333662980)
    print('21-site signed classes', total, signed, 'even', even, 'odd', odd)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--words', help='Check an odd reflection-reversal word bank.')
    parser.add_argument('--shift-counts', action='store_true')
    args = parser.parse_args()
    if args.words:
        audit_reflection_words(args.words)
    elif args.shift_counts:
        check_shift_counts()
    else:
        main()
