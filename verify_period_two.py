"""Check the diameter bound for all rotations of two-periodic position maps."""
from collections import Counter
from functools import cache
from pathlib import Path

from wrapped4_paired_blocks import replay


BASE = Path(__file__).resolve().parent
H = (0, 14, 14, 14, 14, 14, 14, 16, 26, 28, 28, 28, 28, 30, 32, 38, 40,
     42, 42, 42, 44, 46, 50, 52, 54, 56, 56, 58, 60, 62, 64, 66, 68, 70, 70)
ALTERNATING = {
    6: (-8, 4, 5, 2, -7, 5, 5),
    9: (8, 6, 4, -7, -10, -12, 2, -14, 5, -7, -9, 11, -10, 8),
}


def allowance(size):
    return H[size] if size < 35 else H[26+(size-26)%9]+16*((size-26)//9)


def capacity(m):
    return (m*m+4)//3


def batch_tables():
    tokens = iter((BASE/'stable_residue_bounds.txt').read_text().split())
    tables = [[]] + [[int(next(tokens)) for _ in range(3**k)] for k in range(1, 8)]
    assert next(tokens, None) is None
    for k, word in ALTERNATING.items():
        source = [k+i//2 if i%2 else i//2 for i in range(2*k-1)]
        assert replay(source, word, False) == list(range(2*k-1))
        assert 3*len(word)-k*(k-1)//2 == 6
    return tables


@cache
def alternating_cost(size):
    best = allowance(size)
    for k in ALTERNATING:
        if k <= size:
            best = min(best, 6+alternating_cost(size-k))
    return best


def place(positions, tables):
    """Least excess using residue batches, consecutive triples, and the two alternating words."""
    best = [0] + [10**8]*len(positions)
    removed = 0
    advance = []
    for p in positions:
        advance.append(p-(removed & ((1 << p)-1)).bit_count())
        removed |= 1 << p
    removed = 0
    for j, p in enumerate(positions):
        code = 0
        for k in range(1, min(7, len(positions)-j)+1):
            code = 3*code+advance[j+k-1]%3
            best[j+k] = min(best[j+k], best[j]+tables[k][code])
        local = [v-(removed & ((1 << v)-1)).bit_count() for v in positions[j:j+9]]
        for k in (3, 6, 9):
            if k > len(local):
                break
            if all(local[i] == local[0]+i for i in range(k)):
                best[j+k] = min(best[j+k], best[j])
            if k in ALTERNATING and all(local[i] == local[0]+2*i for i in range(k)):
                best[j+k] = min(best[j+k], best[j]+6)
        removed |= 1 << p
    return best[-1]


def positions(m, k, fixed, parity):
    n = 2*m
    sigma = [(i+2*k)%n if i%2 == parity else i for i in range(n)]
    selected = [v > i or (v == i and i//2 in fixed) for i, v in enumerate(sigma)]
    first = sorted((i for i in range(n) if selected[i]), key=sigma.__getitem__)
    second = [v for i, v in enumerate(sigma) if not selected[i]]
    return first, second


def certify(m, k, s, tables):
    b = m-k+s
    area, q = b*(2*m-b), k*(m-k)
    adjacent = area-q
    budget = capacity(m) - ((capacity(m)-adjacent)%2)
    excess = 3*(budget+2)-adjacent-1
    if allowance(b)+allowance(2*m-b) <= excess:
        return 'widths'
    if k < 2:
        return 'rotation or neighboring swaps'
    long = max(0, m-k-s)
    if 2*alternating_cost(long)+allowance(b-long)+allowance(2*m-b-long) <= excess:
        return 'alternating batches'
    for origin in dict.fromkeys((0, m-s, k, m-k, *range(m))):
        fixed = {(origin+i)%m for i in range(s)}
        for parity in range(2):
            front, back = positions(m, k, fixed, parity)
            assert len(front) == b
            if place(front, tables)+place(back, tables) <= excess:
                return 'individual layouts'
    return None


def verify():
    tables = batch_tables()
    counts = Counter()
    pending = []
    for m in range(10, 160):
        for k in range(m//2+1):
            for s in range(m+1):
                result = certify(m, k, s, tables)
                counts[result] += 1
                if result is None:
                    pending.append((m,k,s))
    words = {
        (10, 2, 0): (-6,4,-5,-8,2,-10,-12,-14,20,-16,-17,-18,7,15,-19,-1,-3,
                     -4,-6,13,11,-8,-9,-12,-11,-16,-15,2,4,3,5,-2,-20,-19),
        (10, 2, 2): (20,18,16,-1,14,12,10,-17,8,6,4,-18,2,15,13,11,1,9,19,7,
                     -12,18,5,16,15,13,-2,-1,-3,20,2,-19),
    }
    assert set(pending) == set(words)
    for (m,k,s), word in words.items():
        n, b = 2*m, m-k+s
        source = [(i+b+(2*k if i%2 == 0 else 0))%n for i in range(n)]
        assert len(word) <= capacity(m) and replay(source, word, True) == list(range(n))
    counts['literal word'] = counts.pop(None)
    print('Finite period-two charts:', dict(counts))


if __name__ == '__main__':
    verify()
