"""Check the lap permutation, the two chart counterexamples, and exact small physical distances."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path

from verify_fixed_label_bound import q_value
from verify_rotated_triple_maxima import distances
from verify_triple_tiles import turn


def through_counts(v):
    inverse = [0] * len(v)
    for i, y in enumerate(v):
        inverse[y] = i
    up = sum(inverse[i] < i < v[i] for i in range(len(v)))
    down = sum(v[i] < i < inverse[i] for i in range(len(v)))
    return up, down


def lift(v):
    n = len(v)
    b = sum(y > i for i, y in enumerate(v))
    w = [y + b - n * (y > i) for i, y in enumerate(v)]
    return b, w


def examples():
    for k in range(3, 41):
        for block in ((1, 2, 0), (3, 2, 1, 0)):
            s = len(block)
            v = [s * j + y for j in range(k) for y in block]
            n = len(v)
            b, w = lift(v)
            disp = [y-i for i, y in enumerate(w)]
            assert sum(disp) == 0 and max(disp) - min(disp) < n
            positive = [y for i, y in enumerate(w) if disp[i] > 0]
            negative = [y for i, y in enumerate(w) if disp[i] < 0]
            if s == 3:
                assert all(x < y for strand in (positive, negative)
                           for x, y in zip(strand, strand[1:] + [strand[0] + n]))
                assert disp == [1-k, 1-k, 2*k-2] * k
                assert q_value(v) == 2*k
                for t in range(n):
                    chart = [(v[(i+t) % n]-t) % n for i in range(n)]
                    assert sum(through_counts(chart)) == k
            else:
                assert through_counts(v) == (0, 0) and q_value(v) == n//2
                assert disp == [3-b, 1-b, b-1, b-3] * k
                assert w[2] > w[3] > w[4] and disp[2] > 0 and disp[3] > 0


def ring_from_digits(word):
    """Reconstruct both ordered types and the degree-zero affine targets."""
    h = [int(x)//3+1 for x in word]
    g = [int(x)%3 for x in word]
    a, b = len(word), sum(g)
    n = a+b
    assert all(g[i-1] <= h[i] <= g[i-1]+h[i-1] for i in range(a))
    right, site = [], 0
    for gap in g:
        right.append(site)
        site += 1+gap
    left = sorted(set(range(n))-set(right))
    w = [0]*n
    for r, skip in zip(right, h):
        w[r] = r+b-skip
    slots = sorted(set(range(n))-{w[r]%n for r in right})
    assert len(slots) == b
    excess = sum(w[r]-r for r in right)+sum(slots)-sum(left)
    assert excess % n == 0
    index = -excess//n
    for j, r in enumerate(left):
        quotient, residue = divmod(index+j, b)
        w[r] = slots[residue]+n*quotient
        assert 0 <= r-w[r] < a
    assert sum(w) == n*(n-1)//2
    for strand in (right, left):
        assert all(w[i] < w[j] for i, j in zip(strand, strand[1:]))
        assert w[strand[-1]] < w[strand[0]]+n
    return right, left, w


def language_examples():
    for word in ('33'+'5'*11, '33542401242424111', '023010125554'):
        right, left, w = ring_from_digits(word)
        a, b = len(right), len(left)
        assert all(w[i] < i for i in left) and all(w[i] > i for i in right)
        assert b > a >= 12 and b % 3 == 1
        if word.startswith('33'):
            assert [(right[j], int(word[j])//3+1) for j in range(3)] == [(0,2),(1,2),(2,2)]
        else:
            gaps = [int(x)%3 for x in word]
            assert a == 12 and b == 13
            # At the second letter and offset two, the first five following
            # gaps still leave fewer than five left tokens. The sixth suffices.
            assert sum(gaps[1:7]) < 5 <= sum(gaps[1:8])
            assert a-(1+6+2) == 3


def left_laps(right, left, w, laps):
    n = len(w)
    s = next(i for i in left if all((i-j)%n in right for j in (1,2,3)))
    start = left.index(s)
    disp = [y-i for i, y in enumerate(w)]
    for t in range(laps):
        for j in range(len(left)):
            pivot = (left[(start+j)%len(left)]-3*t)%n
            slots = [(pivot-3+k)%n for k in range(4)]
            a, b, c, d = (disp[x] for x in slots)
            for x, v in zip(slots, (d+3, a-1, b-1, c-1)):
                disp[x] = v
    return [i+d for i, d in enumerate(disp)]


def strand_counts(w, left):
    n = len(w)
    group = set(left)
    disp = [y-i for i,y in enumerate(w)]
    span = max(disp)-min(disp)
    outgoing = [[0,0] for _ in w]
    incoming = [[0,0] for _ in w]
    for i,y in enumerate(w):
        for gap in range(1, span):
            period, j = divmod(i+gap, n)
            if y > w[j]+period*n:
                same = (i in group) == (j in group)
                outgoing[i][same] += 1
                incoming[j][same] += 1
    same_left = sum(outgoing[i][1] for i in group)
    same_right = sum(outgoing[i][1] for i in range(n) if i not in group)
    drift = {i: outgoing[i][1]-incoming[i][1] for i in group}
    mixed = sum(min(outgoing[i][0], incoming[i][0]) for i in group)
    return same_left, same_right, drift, mixed, sum(map(sum,outgoing))


def mixed_lap_tests():
    checked = 0
    for digits in ('33'+'5'*11, '33542401242424111', '023010125554'):
        right, left, base = ring_from_digits(digits)
        n = len(base)
        for swap_right in (False, True):
            for i in range(len(left)):
                for gap in (1, len(left)//2):
                    w = base[:]
                    s, t = left[i], left[(i+gap)%len(left)]
                    w[s], w[t] = w[t], w[s]
                    if swap_right:
                        s, t = right[0], right[len(right)//2]
                        w[s], w[t] = w[t], w[s]
                    a, b, drift, _, _ = strand_counts(w, left)
                    for p in range(1, len(right)//3+1):
                        y = left_laps(right, left, w, p)
                        slots = [(i-3*p)%n for i in left]
                        ca, cb, new_drift, mixed, length = strand_counts(y, slots)
                        assert (ca,cb) == (a,b)
                        assert all(new_drift[j] == drift[i] for i,j in zip(left,slots))
                        assert length == a+b+2*mixed+sum(abs(w[i]-i+3*p-drift[i]) for i in left)
                        assert b != 0 or mixed == 0
                        checked += 1
    print('Mixed-lift inversion identities', checked, flush=True)


def mirror_lap_tests():
    charts = 0
    for n in range(6, 12):
        for mask in range(1, 1 << n):
            right = [i for i in range(n) if mask >> i & 1]
            a = len(right)
            b = n-a
            if right[0] != 0 or b < 3 or a < 3:
                continue
            g = [(right[(j+1)%a]-i-1)%n for j, i in enumerate(right)]
            if max(g) > 2 or not any(g[i-1] == g[i] == 0 for i in range(a)):
                continue
            for h in product((1, 2), repeat=a):
                if any(not g[i-1] <= h[i] <= g[i-1]+h[i-1] for i in range(a)):
                    continue
                digits = ''.join(str(3*(x-1)+y) for x,y in zip(h,g))
                _, left, w = ring_from_digits(digits)
                skips = [a+w[i]-i for i in left]
                assert sum(skips) == sum(h)
                for p in range(a//3+1):
                    y = left_laps(right, left, w, p)
                    length = sum(abs((y[j]-v)//n) for i,v in enumerate(y) for j in range(i+1,n))
                    assert length == sum(abs(hh-(a-3*p)) for hh in skips)
                    charts += 1
    for a in range(4, 101, 3):
        right, left, w = ring_from_digits('33'+'5'*(a-2))
        b, n = len(left), len(w)
        assert [x for x in left if a+w[x]-x != 1] == [n-2,n-1]
        p = (a-1)//3
        board = [v%n for v in left_laps(right, left, w, p)]
        turn(board, b, True)
        turn(board, b, True)
        assert board == list(range(n)) and b*p+2 <= (a*b+4)//3
    for word, pivot, donor, start, suffix in [
        ('33542401242424111', 20, 6, 18,
         [-16,-17,14,12,10,-27,3,4,4,6,-3,7,-21,22,22,-25,22,-25,30,29,29,32,33]),
        ('023010125554', 4, 21, 1, [11,-20,22,3,3,-2,-3,10,8,5,5,8,19,18,16,15,23]),
    ]:
        right, left, w = ring_from_digits(word)
        a, b, n = len(right), len(left), len(w)
        assert pivot in right and donor in left
        rows = sorted((set(right)-{pivot})|{donor})
        j = rows.index(start)
        board = [y%n for y in w]
        for t in range((b-4)//3):
            for i in range(a):
                turn(board, (rows[(j-i)%a]+3*t)%n+1, True)
        for move in suffix:
            turn(board, move, True)
        assert board == list(range(n)) and a*((b-4)//3)+len(suffix) <= (a*b+4)//3
    print('Mirror lap affine lengths', charts, 'reversed block examples through 100 right-movers,'
          ' mixed and short-seam replay lengths 108 and 53', flush=True)

def pair_layout(runs):
    q, a = len(runs), sum(runs)
    b, n = 2*q, a+2*q
    starts = []
    pos = 0
    for size in runs:
        starts.append(pos)
        pos += size+2
    left = [s+j for s in starts for j in (0, 1)]
    right = sorted(set(range(n))-set(left))
    w = [i+b-2 for i in range(n)]
    for s, size in zip(starts, runs):
        for i in (s, s+1):
            w[i] = i+size-a
    assert sum(w) == n*(n-1)//2 and len({y%n for y in w}) == n
    return starts, left, right, w


def paired_gap_word(runs):
    """Construct a sorting word when a gap contains three right tokens, allowing the auxiliary zero gaps."""
    from verify_interval_cycle_distance import interval_words
    from wrapped4_runs import rectangle

    q, a = len(runs), sum(runs)
    b, n = 2*q, a+2*q
    maximum = max(runs)
    assert n >= 9 and maximum >= 3
    starts, left, right, w = pair_layout(runs)
    # The independent six-letter constructor starts at the first right token.
    if min(runs) > 0:
        _, _, from_letters = ring_from_digits(''.join('3'*(size-1)+'5' for size in runs))
        assert all((2+from_letters[i])%n == w[(i+2)%n]%n for i in range(n))
    if q == 1:
        assert w == list(range(n))
        return [], 0
    exceptional = a-maximum == 1
    t = a if exceptional else maximum+2+(a-maximum-2)%3
    p = (a-t)//3
    assert p >= 0 and (exceptional or 2 <= t-maximum <= 4)
    board = [y%n for y in w]
    word = []
    pivot = next(i for i in left if all((i-j)%n in right for j in (1,2,3)))
    lap_start = left.index(pivot)
    for lap in range(p):
        for j in range(b):
            end = left[(lap_start+j)%b]-3*lap
            move = -((end-3)%n+1)
            turn(board, move, True)
            word.append(move)
    positions = [s-3*p for s in starts]
    gaps = list(runs)
    remaining = [t-size for size in runs]
    splits = 0
    first = (runs.index(maximum)+1)%q
    for scan in range(2):
        for step in range(q):
            i = (first+step)%q
            j = (i-1)%q
            d = remaining[i]
            if d == 0:
                continue
            width = d
            if gaps[j] < d:
                assert scan == 0 and gaps[j] >= 3 and d >= 4
                width = 2 if d == 4 else 3
                assert (width+2)//3 + (d-width+2)//3 == (d+2)//3 and d-width >= 2
                splits += 1
            assert width <= gaps[j]
            positions[i] -= width
            begin = positions[i]
            moves = interval_words(n, 2)[0] if width == 1 else rectangle(width, 2, 0)
            for g in moves:
                actual = (begin+abs(g)-1)%n+1
                move = actual if g > 0 else -actual
                turn(board, move, True)
                word.append(move)
            gaps[j] -= width
            gaps[i] += width
            remaining[i] -= width
    assert not any(remaining) and board == list(range(n))
    price = len(word)
    if exceptional:
        assert q == 2 and min(runs) == 1
        assert price == 2*((maximum+2)//3)+4 and 3*price <= a*b+4
    else:
        assert 3*price == a*b-2*a+2*sum((size-a)%3 for size in runs)
        assert 3*price <= a*b+2*(b-a)
    assert price <= (n*n//4+4)//3
    return word, splits


SMALL_PAIR_WORDS = {
    (1,1,1): [-2,9,6,4,-1,-9],
    (2,1,1): [-3,10,7,5,-2,-8,5,7],
    (1,1,1,1): [-4,3,-5,-7,-8,-10,-11,-1,3,-2],
    (2,1,1,1): [10,7,12,4,12,10,7,3,6,-1,-1,3],
    (1,1,1,1,1): [12,9,6,3,15,-12,15,9,6,3,2,-12,14,6,-11,8],
    (1,)*7: [12,14,-17,14,-17,-19,-20,-1,-2,9,12,-4,7,6,10,9,5,8,
             -11,-13,3,6,21,18,16,3,-13,21,16,18],
    (2,)+(1,)*6: [7,4,3,22,19,16,13,10,9,7,6,3,22,19,16,13,12,10,9,6,
                 3,22,19,16,15,13,12,9,6,3,22,-16,19,16],
    (1,)*8: [24,21,18,15,12,9,6,3,2,24,21,18,15,12,9,6,5,3,24,21,18,15,
             12,9,8,6,3,24,21,18,15,11,14,18,20,6,11,8,24,2],
}


def short_gap_word(runs):
    """Introduce a gap of three by conjugating four-turns and sort the original physical board."""
    q = len(runs)
    starts, _, _, w = pair_layout(runs)
    n, b = len(w), 2*q
    assert n >= 9 and set(runs) <= {1,2}

    def shift(move, distance):
        position = (abs(move)-1+distance)%n+1
        return position if move > 0 else -position

    first = runs.index(max(runs))
    key = tuple(runs[first:])+tuple(runs[:first])
    if key in SMALL_PAIR_WORDS:
        word = [shift(g, starts[first]) for g in SMALL_PAIR_WORDS[key]]
    else:
        gaps = list(runs)
        changes = []

        def change(i, direction):
            # The two middle sites belong to pair i. Both exterior sites are right tokens.
            i %= q
            j = (i-1)%q
            assert min(gaps[j], gaps[i]) >= 1
            changes.append(direction*((starts[i]-1)%n+1))
            starts[i] += direction
            gaps[j] += direction
            gaps[i] -= direction

        if max(runs) == 2:
            donor = next((i+1 for i in range(q) if runs[i] == 2 and runs[(i+1)%q] == 1), 1)
            change(donor, 1)
        else:
            change(1, -1)
            if q%3 == 1:
                change(2, -1)
                change(3, 1)
            else:
                change(2, 1)
        middle, _ = paired_gap_word(gaps)
        word = ([-g for g in changes] + [shift(g, starts[0]) for g in middle] +
                [shift(g, b-2) for g in reversed(changes)])
    board = [y%n for y in w]
    for move in word:
        turn(board, move, True)
    assert board == list(range(n)) and len(word) <= (n*n//4+4)//3, (runs, len(word))
    return word


def check_paired_gaps():
    from random import Random

    count = split = 0
    for a in range(3, 14):
        for q in range(1, a+1):
            if a+2*q < 9:
                continue
            for cuts in combinations(range(1,a), q-1):
                r = [v-u for u,v in zip((0, *cuts), (*cuts, a))]
                if max(r) >= 3:
                    _, partial = paired_gap_word(r)
                    count += 1
                    split += partial > 0
    random = Random(885)
    for _ in range(140):
        q = random.randrange(2, 25)
        r = [random.randrange(1, 12) for _ in range(q)]
        r[-1] = max(3, r[-1])
        paired_gap_word(r)
    assert len(paired_gap_word([3]+[1]*10)[0]) == 88
    assert split > 0
    print('Paired-gap labeled words', count, 'through 13 right tokens,', split,
          'with a split, plus 140 larger words and the 88-turn example', flush=True)
    short = 0
    for q in range(3, 10):
        for r in product((1,2), repeat=q):
            short_gap_word(r)
            short += 1
    for q in range(10, 46):
        for r in ([1]*q, [2]*q, [2]+[1]*(q-1), [random.randrange(1,3) for _ in range(q)]):
            short_gap_word(r)
            short += 1
    print('Short-gap physical words', short, 'including all eight exceptional words', flush=True)

def check_wider_blocks():
    from random import Random
    from verify_interval_cycle_distance import interval_words
    from wrapped4_runs import rectangle

    count = 0
    random = Random(887)
    for width in range(3, 13):
        for q in range(2, 10):
            for runs in ([1]*q, [0]*(q-1)+[5], [random.randrange(7) for _ in range(q)]):
                b, a = width*q, sum(runs)
                n, shift = a+b, b-width
                if n < 9 or not a:
                    continue
                tail = 0 if shift%3 == 0 else 2+(shift-2)%3
                assert tail <= width and (shift-tail)%3 == 0
                board, right, groups = [], [], []
                for size in runs:
                    for _ in range(width):
                        board.append((len(board)+size-a)%n)
                    start = len(board)
                    groups.append((start, size))
                    for j in range(size):
                        right.append(start+j)
                        board.append((start+j+shift)%n)
                pivot = next(j for j,r in enumerate(right) if
                             all((r+k)%n not in right for k in (1,2,3)))
                price = 0
                for lap in range((shift-tail)//3):
                    for j in range(a):
                        turn(board, (right[(pivot-j)%a]+3*lap)%n+1, True)
                        price += 1
                for start, size in groups:
                    if size == 0 or tail == 0:
                        continue
                    word = interval_words(n, tail)[0] if size == 1 else rectangle(size, tail, 0)
                    for g in word:
                        pos = (start+shift-tail+abs(g)-1)%n+1
                        turn(board, pos if g > 0 else -pos, True)
                        price += 1
                assert board == list(range(n))
                assert 3*price <= a*shift+10*q and price <= (n*n//4+4)//3
                if tail == 0:
                    assert 3*price == a*shift
                count += 1
    print('Wider cyclic block words', count, 'including empty and unequal gaps', flush=True)


def check_laps():
    starts = moves = 0
    for n in range(4, 13):
        for mask in range(1, (1 << n) - 1):
            left = [i for i in range(n) if mask >> i & 1]
            right = [i for i in range(n) if not mask >> i & 1]
            for j, start in enumerate(right):
                if any((start+t) % n not in left for t in (1, 2, 3)):
                    continue
                board = list(range(n))
                for lap in range(1, 4):
                    for i in range(len(right)):
                        r = right[(j-i) % len(right)]
                        q = (r+3*(lap-1)) % n
                        slots = [(q+t) % n for t in range(4)]
                        labels = [board[a] for a in slots]
                        assert labels[0] == r and all(x in left for x in labels[1:])
                        for a, x in zip(slots, labels[1:] + labels[:1]):
                            board[a] = x
                        moves += 1
                    for r in right:
                        assert board[(r+3*lap) % n] == r
                    for h, r in enumerate(left):
                        assert board[(r+3*lap) % n] == left[(h+3*lap) % len(left)]
                starts += 1
    print('Lap starts', starts, 'physical four-turns', moves, flush=True)


def check_macros(path):
    from agy_branch.verify_two_guard_unrestricted_slope import bfs_line_distances
    distances_on_line = bfs_line_distances(9)
    rows = set()
    slack = Counter()
    for line in path.read_text().splitlines():
        width, source, target, price = line.split()
        width, price = int(width), int(price)
        assert 2 <= width <= 6 and len(source) == len(target) == width
        assert sorted(source) == sorted(target) and set(source) == {'0', '1'}
        assert (source, target) not in rows
        rows.add((source, target))
        # Separate lists keep all labels of both types in their original order.
        order = {c: iter([i for i, v in enumerate(source) if v == c]) for c in '01'}
        move = [next(order[c]) for c in target]
        best = 255
        for start in range(10-width):
            p = list(range(9))
            p[start:start+width] = [start+i for i in move]
            best = min(best, distances_on_line[tuple(p)])
        assert best <= price, (source, target, best, price)
        slack[price-best] += 1
    assert len(rows) == 498
    print('Stable macros on a labeled line of nine', len(rows),
          'by unused moves', dict(sorted(slack.items())), flush=True)


def chart_counts(n, u):
    # Count paths with the through-side still unspecified. At height h, a
    # closing has h*h choices, and a through-step has h once its side is fixed.
    dp = {(0, 0): 1}
    for _ in range(n):
        following = Counter()
        for (h, used), count in dp.items():
            following[h+1, used] += count
            if h:
                following[h-1, used] += h*h*count
                if used < u:
                    following[h, used+1] += h*count
        dp = following
    if (n-u) % 2:
        return {}
    s = (n-u)//2
    return {s+j: dp.get((0, u), 0)*comb(u, j) for j in range(u+1)}


def fixed_free_table(n):
    d4 = distances(n, 4)
    d2 = distances(n, 2)
    assert len(d4) == len(d2) == factorial(n)
    groups = Counter()
    peaks = {}
    for v in permutations(range(n)):
        if any(i == y for i, y in enumerate(v)):
            continue
        b, w = lift(v)
        up, down = through_counts(v)
        u = up + down
        assert 2*b-n == up-down
        p = bytes(y % n for y in w)
        area = b*(n-b)
        assert d2[p] == area - q_value(v)
        if u not in (1, 2):
            continue
        group = (u, b)
        groups[group] += 1
        score = 3*d4[p]-area
        if group not in peaks or score > peaks[group][0]:
            peaks[group] = (score, p)
    for (u, b), (score, witness) in sorted(peaks.items()):
        assert chart_counts(n, u)[b] == groups[u, b]
        print(n, b, u, groups[u, b], score, d4[witness], ','.join(map(str, witness)), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=9, choices=range(5, 11), metavar='N')
    parser.add_argument('--macros', type=Path, help='also audit the 498 rows in CLAUDE_macro_table.txt')
    args = parser.parse_args()
    examples()
    language_examples()
    mirror_lap_tests()
    mixed_lap_tests()
    check_paired_gaps()
    check_wider_blocks()
    check_laps()
    if args.macros:
        check_macros(args.macros)
    print('n b u charts max(3*d4-area) d4 physical_witness', flush=True)
    for size in range(5, args.through+1):
        fixed_free_table(size)
