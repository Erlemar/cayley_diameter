"""Check the physical diameter cap for every repetition of a balanced five-letter tight word."""
import gzip
from itertools import product
from pathlib import Path

from verify_tight_ring_charts import ring_from_digits
from verify_triple_tiles import turn
from wrapped4_bridge import apply_affine
from wrapped4_general import shifted
from wrapped4_runs import rectangle


WORDS = Path(__file__).with_name('tight_ring_period_five_words.txt.gz')


def necklaces():
    words = set()
    for letters in product(range(6), repeat=5):
        gap = [d % 3 for d in letters]
        skip = [1 + d // 3 for d in letters]
        if sum(gap) != 5 or not all(gap[i-1] <= skip[i] <= gap[i-1]+skip[i-1] for i in range(5)):
            continue
        word = ''.join(map(str, letters))
        words.add(min(word[i:]+word[:i] for i in range(5)))
    assert len(words) == 96
    return words


def relative_order(word, copies, seam):
    right, _, lift = ring_from_digits(word)
    local = [x + (-5 if i in right else 5) for i, x in enumerate(lift)]
    n = 10 * copies
    order = [local[i % 10] + 10 * (i // 10) - seam for i in range(seam, seam+n)]
    assert sorted(order) == list(range(n))
    _, _, physical = ring_from_digits(word * copies)
    assert all((x+n//2) % n == (physical[(seam+i) % n]-seam) % n for i, x in enumerate(order))
    return order


def replay(order, front, back):
    n = len(order)
    assert all(1 <= abs(g) <= n-3 for g in (*front, *back))
    board = list(order)
    for g in front:
        turn(board, g)
    board = board[n//2:] + board[:n//2]
    for g in back:
        turn(board, g)
    assert board == list(range(n))


def join_neutral(base, extra):
    small, front, back = base
    large, front60, back60 = extra
    m, n = len(small), len(small) + len(large)
    assert len(large) == 60
    h = m // 2
    order = small + [x + m for x in large]
    left = front + list(shifted(front60, m, n)) + rectangle(h, 30, h)
    right = rectangle(30, h, h) + back + list(shifted(back60, m, n))
    assert len(left)+len(right) == len(front)+len(back)+len(front60)+len(back60)+20*h
    return order, left, right


def linear_certificates(words):
    cases = {}
    with gzip.open(WORDS, 'rt', encoding='ascii') as source:
        for line in source:
            header, first, last = line.split('|')
            word, r, c = header.split()
            r, c = int(r), int(c)
            key = word, r, c
            assert key not in cases and word in words and 1 <= r <= 6 and 0 <= c < 10
            front, back = [int(x) for x in first.split()], [int(x) for x in last.split()]
            order = relative_order(word, r, c)
            replay(order, front, back)
            assert len(front)+len(back) <= (300 if r == 6 else (25*r*r+4)//3)
            cases[key] = order, front, back
    neutral = {word for word, r, c in cases if r == 6}
    assert neutral == words - {'44444'}
    certified = set()
    for (word, r, c), tile in cases.items():
        # Equal seams make the two relative orders exact consecutive copies of the original ring.
        if (word, 6, c) in cases:
            joined = join_neutral(tile, cases[word, 6, c])
            assert joined[0] == relative_order(word, r+6, c)
            replay(*joined)
            assert len(joined[1])+len(joined[2]) <= (25*(r+6)**2+4)//3
            certified.add((word, r))
    missing = {(word,r) for word in words for r in range(1,7)} - certified
    assert missing == {('11111',1)} | {('44444',r) for r in range(1,7)}
    assert len(cases) == 570 and sum(len(f)+len(b) for _,f,b in cases.values()) == 70_669
    neutral_count = sum(r == 6 for _,r,_ in cases)
    print('Replayed', len(cases), 'two-part words with', neutral_count, 'sixty-site certificates.')


# Direction of the moving type, number of laps, preparation and finishing turns.
AFFINE = {
    '12413': (
        (-1, 1, (2,), (9,-8)), (-1, 2, (-6,-9), (-5,-6,-9)),
        (-1, 3, (3,-4), (2,1,-7,-3,10,9,6)), (-1, 6, (2,), (4,-3)),
        (-1, 7, (-6,-9), (-10,-1,-4)), (-1, 8, (3,-4), (-2,7,6,-8,5,4,1))),
    '44444': (
        (1, 0, (1,2), (9,7,-4,5,-3)), (1, 2, (5,-4), (-7,-8,3,4)),
        (-1, 4, (1,6), (3,5,-3)), (1, 5, (1,2), (-8,-10,4,1,2)),
        (1, 7, (5,-4), (8,-2,9,-3)), (-1, 9, (1,6), (8,10,-8))),
}


def laps(right, direction, count):
    right = set(right)
    moves = []
    for _ in range(count):
        active = right if direction == 1 else set(range(10))-right
        start = min(i for i in active if all((i+direction*j)%10 not in active for j in (1,2,3)))
        for i in sorted(active, key=lambda i: ((start-i)*direction)%10):
            moves.append(i+1 if direction == 1 else -((i-3)%10+1))
        right = {(i+3*direction)%10 for i in right}
    return moves


def affine_certificates():
    for word, seeds in AFFINE.items():
        for r, (direction, count, front, back) in enumerate(seeds, 1):
            right, _, actual = ring_from_digits(word*r)
            initial = actual[:10]
            assert all(y == initial[i%10]+10*(i//10) for i,y in enumerate(actual))
            target_residues = {initial[i]%10 for i in right if i < 10}
            after = apply_affine(initial, front)
            red = {i for i,x in enumerate(after) if x%10 in target_residues}
            extra = laps(red, direction, 10)
            assert len(extra) == 50
            # Read the original token at the final site, including its period index.
            assert apply_affine(range(10), extra) == [i+(-30 if i in red else 30) for i in range(10)]
            middle = laps(red, direction, count)
            base_cost = len(front)+len(middle)+len(back)
            assert apply_affine(after, [*middle, *back]) == list(range(10)) and 3*base_cost <= 25*r
            if word == '12413':
                assert 25*r-3*base_cost == (3,1,5)[r%3]
            for t in range(3):
                copies = r+6*t
                _, _, physical = ring_from_digits(word*copies)
                assert all(y == initial[i%10] + 10*(i//10)
                           + (30*t if i%10 in right else -30*t) for i,y in enumerate(physical))
                n = len(physical)
                board = [x % n for x in physical]
                turns = [*front, *(extra*t), *middle, *back]
                for g in turns:
                    for j in range(copies):
                        turn(board, g+10*j if g > 0 else g-10*j, cyclic=True)
                assert board == list(range(n)) and copies*len(turns) <= (25*copies**2+4)//3
    print('Checked both periodic affine constructions and 36 labeled physical examples.')


def alternating_matching():
    # At every k the relative order is the perfect neighboring matching.
    right, _, lift = ring_from_digits('11111')
    assert [y+(-5 if i in right else 5) for i,y in enumerate(lift)] == [
        i+(-1 if i%2 == 0 else 1) for i in range(10)]
    board = [y%10 for y in lift]
    for g in (-5,-7,-9,2,-9,8,-10,6):
        turn(board, g, cyclic=True)
    assert board == list(range(10))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    linear_certificates(necklaces())
    alternating_matching()
    affine_certificates()
    print('Every positive repetition of all 96 balanced five-letter necklaces meets the physical cap.')
