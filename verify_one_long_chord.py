"""Verify the sharp bound at every rotation of a matching with one long chord."""
from pathlib import Path
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_growth import all_cut_bounds, envelope
from wrapped4_intervals import check, concatenate, insert_physical_many


def matching(a, c):
    edge = 2*a+1
    n = 2*(1+a+c)
    mate = [0]*n
    mate[0], mate[edge] = edge, 0
    for lo, hi in ((1, edge), (edge+1, n)):
        for i in range(lo, hi, 2):
            mate[i], mate[i+1] = i+1, i
    return mate


def cap(h):
    return (h*h+4)//3


def triangle(a, c, b):
    h = 1+a+c
    def ears(k):
        return 8*(k//6)+(0, 5, 4, 5, 6, 7)[k%6]
    area = b*(2*h-b)
    rotation = (0 if not b else max(5, (2*h+11)//3) if b == 1 else area//3+area%3)
    return ears(a)+ears(c)+5+2*(2*min(a, c)//3)+rotation


def growth(a, c, b, anchor):
    x, y, old_b, _, _, word = anchor
    def grows(i, j):
        return a >= i and c >= j and (a-i)%6 == (c-j)%6 == 0
    if not (grows(x, y) or grows(y, x)):
        return False
    h, old_h = 1+a+c, 1+x+y
    bins = (h-old_h)//6
    for e in (old_b, 2*old_h-old_b):
        diff = b-e
        if diff%3 or not 0 <= diff <= 12*bins:
            continue
        j = abs(6*bins-diff)//3
        charge = 6*j+12*max(0, j-bins)
        cost = b*(2*h-b)+3*len(word)-e*(2*old_h-e)+charge
        if cost <= 3*cap(h):
            return True
    return False


def read():
    anchors, literals, small = [], {}, {}
    for row in Path(__file__).with_name('one_long_chord_words.txt').read_text().splitlines():
        if not row or row.startswith('#'):
            continue
        kind, *fields = row.split()
        v = list(map(int, fields))
        if kind == 'T':
            pairs, e, split, *word = v
            source = tuple(i^1 if i < 2*pairs else i for i in range(12))
            tile = source, e, word[:split], word[split:]
            check(tile)
            small[pairs, e] = tile
            continue
        a, c, b, *tail = v
        h, n = 1+a+c, 2*(1+a+c)
        if kind == 'A':
            cut1, cut2, *word = tail
            assert cut1 in range(1, 2*a+2, 2)
            assert cut2 in {j % n for j in range(2*a+2, n+1, 2)}
            bounds = all_cut_bounds(envelope(n, word))
            for cut in (cut1, cut2):
                lo, hi = bounds[cut]
                assert lo >= cut+b-n and hi <= cut+b
            anchors.append((a, c, b, cut1, cut2, word))
        else:
            assert kind == 'W'
            word = tail
            literals[a, c, b] = word
        assert all(1 <= abs(m) <= n for m in word) and len(word) <= cap(h)
        out = apply_affine([(v+b) % n for v in matching(a, c)], word)
        assert [v % n for v in out] == list(range(n))
    assert [sum(len(w) for w in small[j, 0][2:]) for j in range(1, 7)] == [5, 4, 5, 6, 7, 8]
    assert [sum(len(w) for w in small[6, e][2:]) for e in (0, 3, 6)] == [8, 11, 12]
    return anchors, literals, small


def verify():
    anchors, literals, small = read()
    counts = [0]*3
    for h in range(11, 20):
        for a in range(1, (h-1)//2+1):
            c = h-1-a
            for b in range(h+1):
                if triangle(a, c, b) <= cap(h):
                    counts[0] += 1
                elif any(growth(a, c, b, w) for w in anchors):
                    counts[1] += 1
                else:
                    assert (a, c, b) in literals, (a, c, b)
                    counts[2] += 1
    cases = 0
    for h in range(20, 26):
        for a in range(1, (h-1)//2+1):
            c = h-1-a
            for b in range(8, h+1):
                assert any(growth(a, c, b, w) for w in anchors), (a, c, b)
                cases += 1
    rng = Random(440)
    for a, c, b, cut1, cut2, word in anchors:
        pieces = []
        for cut in (cut1, cut2):
            items = [small[6, rng.choice((0, 3, 6))] for _ in range(rng.randrange(1, 4))]
            pieces.append((cut, concatenate(items)))
        source, grown = insert_physical_many(matching(a, c), b, word, pieces)
        n = len(source)
        offset = b+sum(tile[1] for _, tile in pieces)
        origin = sum(len(tile[0]) for d, tile in pieces if d == 0)
        aligned = [(source[(i+origin) % n]-offset-origin) % n for i in range(n)]
        assert aligned == matching(a+len(pieces[0][1][0])//2, c+len(pieces[1][1][0])//2)
        out = apply_affine(source, grown)
        assert [v % n for v in out] == list(range(n))
        charge = 3*len(word)-b*(2*(1+a+c)-b)
        charge += sum(3*(len(f)+len(g))-e*(len(p)-e) for _, (p, e, f, g) in pieces)
        assert 3*len(grown)-offset*(n-offset) == charge
    print(len(anchors), 'protected words and', len(literals), 'physical words.')
    print('Small sizes by triangle, growth and physical word:', counts)
    print('All', cases, 'entries in the induction band have a growing certificate.')


if __name__ == '__main__':
    verify()
