"""Two displaced triples in a paired half-turn, with every extra crossing identified."""

from collections import Counter

from wrapped4_alternating import perfect_finish
from wrapped4_bridge import apply_affine
from wrapped4_general import inverse_lift, minimum_lift, outgoing_counts, target


def four_turn(board, move):
    sites = [(abs(move) - 1 + j) % len(board) for j in range(4)]
    window = [board[j] for j in sites]
    step = 1 if move > 0 else -1
    for j, site in enumerate(sites):
        board[site] = window[(j + step) % 4]


def geometry(t, signs=(-1, 1)):
    if t < 7:
        raise ValueError("The construction uses t >= 7.")
    n, height = 2*t, t-1
    h = (t+1) % 2
    source = [i + (height if i % 2 else -height) for i in range(n)]
    middle = list(range(n))
    turns = [signs[0] * (h+1), signs[1] * (h+5)]
    for move in turns:
        four_turn(middle, move)
    ranks = inverse_lift(middle)
    relative = [target(ranks, value) for value in source]
    return h, source, middle, relative, [-v for v in reversed(turns)]


def sorting_word(t):
    if t % 3 != 1:
        raise ValueError("The physical word uses t congruent to one modulo three.")
    h, source, middle, relative, suffix = geometry(t)
    n, height = len(source), t-1
    s = (h+2-t) % n
    code = outgoing_counts(relative)
    changes = {0: 1, 1: 1, 2: -2, 4: -1, 6: -1}
    expected = [(height if i % 2 else 0) + changes.get((i-s) % n, 0) for i in range(n)]
    assert code == expected and sum(code) == t*(t-1) - 2
    assert max(v-i for i,v in enumerate(relative)) - min(v-i for i,v in enumerate(relative)) == n
    prefix = [-s - 1, 1 + (s+4) % n, 1 + (s+1) % n]
    partial = relative
    for move, net in zip(prefix, (3, 1, 3)):
        partial = apply_affine(partial, [move])
        new = outgoing_counts(partial)
        assert sum(code) - sum(new) == net
        code = new
    assert all(c % 3 == 0 for c in code)
    assert all(code[(s+j) % n] == 0 for j in (-1, 0, 1))
    return source, middle, prefix + perfect_finish(code), suffix


def pair(a, b):
    return (a, b) if a < b else (b, a)


def inversion_pairs(source):
    n = len(source)
    return Counter(pair(value % n, target(source, j) % n)
                   for i, value in enumerate(source) for j in range(i+1, i+n)
                   if value > target(source, j))


def replay(t):
    source, middle, prefix, suffix = sorting_word(t)
    h, n = (t+1) % 2, len(source)
    length = t*(t-1)
    assert len(prefix) == length // 3 and len(suffix) == 2
    assert len(prefix) + 2 <= (n*n+15)//12
    live = [v % n for v in source]
    # Translation by two gives every first physical move from these four representatives.
    assert source == minimum_lift(live)
    for move in (-1, 1, -2, 2):
        neighbor = live.copy()
        four_turn(neighbor, move)
        assert sum(outgoing_counts(minimum_lift(neighbor))) >= length - 1
    crossings = Counter()
    for step, move in enumerate(prefix + suffix, 1):
        # Per-letter comparison of three adjacent exchanges with the physical four-cycle.
        literal = live.copy()
        four_turn(literal, move)
        for offset in ((0, 1, 2) if move > 0 else (2, 1, 0)):
            i = (abs(move)-1 + offset) % n
            j = (i+1) % n
            crossings[pair(live[i], live[j])] += 1
            live[i], live[j] = live[j], live[i]
        assert literal == live
        if step == len(prefix):
            assert live == middle
            assert live[h+1:h+4] == list(range(h, h+3))
            assert live[h+4:h+7] == list(range(h+5, h+8))
    assert live == list(range(n))
    required = inversion_pairs(source)
    assert len(required) == sum(required.values()) == length
    required.update({(h+1,h+3): 2, (h+4,h+6): 2, (h+5,h+7): 2})
    assert crossings == required
    return len(prefix + suffix)


def check_adjacent_routes():
    # The other two signs give six labels from three complete original position pairs.
    for t in range(7, 45):
        n, ell = 2*t, t*(t-1)
        for signs in ((1,-1),(-1,1)):
            h, source, mid, relative, _ = geometry(t, signs)
            assert sum(outgoing_counts(source)) == ell
            assert sum(outgoing_counts(relative)) == ell-2
            assert sum(outgoing_counts(mid)) == 6
            disp = [v-i for i,v in enumerate(relative)]
            assert max(disp)-min(disp) <= n
            if signs == (1,-1):
                marked = set(range(h+1,h+7))
                pairs = [set(v % n for v in source[i:i+2]) for i in range(0,n,2)]
                assert sum(p <= marked for p in pairs) == 3
    print("Exact adjacent routes through the two choices of packet positions:", 76)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_adjacent_routes()
    sizes = list(range(7, 86, 3))
    lengths = [replay(t) for t in sizes]
    for t, smaller, larger in zip(sizes[1:], lengths, lengths[1:]):
        assert larger - smaller == 2*t-4
    total = sum(lengths)
    print("Two simultaneously displaced triples with six extra exchanges:",
          len(sizes), "literal words,", total, "physical four-turns")
    source, middle, prefix, suffix = sorting_word(13)
    print("26 sites:", len(prefix), "turns to the two triples, followed by", suffix)
    print("26-site word:", *prefix, *suffix)
