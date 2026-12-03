"""Verify every finite input to the centered three-bin theorem and replay constructed words.

Run python3 verify_triple_tiles.py without optimization. The compressed data are
space-separated rows: shape, offset in bins, protected cut in bins (-1 if none),
front length, front generators, back generators. Generators are signed and
one-based in the linear interval. No search is used by this verifier.
"""

from collections import Counter
from itertools import product
import random

from wrapped4_triple_tiles import (
    ODD, centers, equivalents, labels, parity, records, sorting_word,
)


def turn(state, move, cyclic=False):
    n = len(state)
    start = abs(move)-1
    assert 0 <= start < (n if cyclic else n-3)
    slots = [(start+i)%n for i in range(4)]
    before = [state[i] for i in slots]
    for j, i in enumerate(slots):
        state[i] = before[(j+(1 if move > 0 else -1))%4]


def shadow(n, start, direction, moves):
    # Expand the three adjacent exchanges of each physical move. At a
    # comparison the right shadow can advance and the left shadow can retreat.
    pos = start
    for move in moves:
        base = abs(move)-1
        for j in (range(3) if move > 0 else (2, 1, 0)):
            if (pos-base-j-1)%n == 0:
                pos += direction
    return pos


def verify_record(t, b, d, a, c):
    k = len(t)
    n = 3*k
    assert all(q in range(6) for q in t) and b in centers(k)
    assert len(a)+len(c) == 3*b*(k-b)+parity(t)
    state = list(labels(t))
    for letter in a:
        turn(state, letter)
    state = state[3*b:]+state[:3*b]
    for letter in c:
        turn(state, letter)
    assert state == list(range(n))
    if d != -1:
        assert 0 < d < k
        back = tuple(-v for v in reversed(c))
        x = 3*d
        assert shadow(n,x,1,a) <= 3*b+shadow(n,x,-1,back)
        assert shadow(n,x,-1,a) >= 3*b-n+shadow(n,x,1,back)


def verify():
    ordinary = {((0,), 0), ((0,), 1)}
    guarded = set()
    rows = Counter()
    for t, b, d, a, c in records():
        verify_record(t, b, d, a, c)
        for s, u, cut, _, _ in equivalents(t,b,d,a,c):
            ordinary.add((s,u))
            if cut >= 0:
                guarded.add((s,u,cut))
        rows[len(t)] += 1

    # Derive the small exact-positive table by joining shorter sharp intervals.
    sizes = {}
    for k in range(2,8):
        count = 0
        for t in product(range(6), repeat=k):
            ps = parity(t)
            for b in centers(k):
                ok = (t,b) in ordinary
                if not ok:
                    ok = any((t[:j],u) in ordinary and (t[j:],b-u) in ordinary
                             for j in range(1,k) if ps or not parity(t[:j])
                             for u in centers(j))
                    if ok:
                        ordinary.add((t,b))
                if k >= 4 or (k in (2,3) and ps) or (k == 2 and not any(v in ODD for v in t)):
                    assert ok, (t,b)
                count += ok
        sizes[k] = count

    # Root with two odd bins, with the distinguished cut just after the first.
    # In every exceptional case check every two-bin even insertion explicitly.
    even = tuple(i for i in range(6) if i not in ODD)
    roots = replacements = greedy = 0
    for k in (4,5):
        for t in product(range(6), repeat=k):
            odd = [j for j,v in enumerate(t) if v in ODD]
            if len(odd) != 2:
                continue
            d = odd[0]+1
            for b in centers(k):
                roots += 1
                if (t,b,d) not in guarded:
                    for pair in product(even, repeat=2):
                        assert (t[:d]+pair+t[d:], b+1, d+2) in guarded
                    replacements += 1
    for k in (5,6):
        for t in product(range(6), repeat=k):
            if sum(v in ODD for v in t[:4]) != 3 or t[-1] not in ODD or any(v in ODD for v in t[4:-1]):
                continue
            for b in centers(k):
                assert (t,b,4) in guarded
                greedy += 1

    # The three-odd, one-even periodic parity word on eight bins.
    odds = sorted(ODD)
    periodic = 0
    for t in product(even, odds, odds, odds, even, odds, odds, odds):
        periodic += 1
        assert any((p,u) in ordinary and not parity(p)
                   for start in range(8) for width in (1,2,3)
                   for p in [(t[start:]+t[:start])[:width]] for u in centers(width))

    # End-to-end paths include long internal gaps, difficult parities and both offsets.
    rng = random.Random(730087)
    shapes = []
    for k in range(4,62):
        shapes.append(tuple(rng.randrange(6) for _ in range(k)))
        shapes.append(tuple(rng.choice(odds) for _ in range(k)))
        shapes.append(tuple(rng.choice(odds if i in (0,1,3,k-1) else even) for i in range(k)))
        shapes.append(tuple(rng.choice(odds if i in (k//4,3*k//4) else even) for i in range(k)))
    for repeat in range(2,12):
        shapes.append(tuple(rng.choice(even if i%4 == 0 else odds) for i in range(4*repeat)))
        shapes.append(tuple(rng.choice(odds if i%4 == 0 else even) for i in range(4*repeat)))
    paths = letters = 0
    for t in shapes:
        k = len(t)
        for b in centers(k):
            word = sorting_word(t,b)
            state = [(v+3*b)%(3*k) for v in labels(t)]
            for g in word:
                turn(state,g,cyclic=True)
            assert state == list(range(3*k)) and len(word) == 3*b*(k-b)+parity(t)
            paths += 1
            letters += len(word)
    print(f"{sum(rows.values()):,} literal words checked. Centered sharp cases by bin count: {sizes}.")
    print(f"{roots:,} two-odd roots, {replacements} exceptional roots expanded, "
          f"{greedy:,} four-odd roots, {periodic:,} periodic cases.")
    print(f"{paths} constructed paths independently replayed, {letters:,} physical moves.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
