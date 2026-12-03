"""Check centered certificates for circular rotations of independently permuted six-site blocks.

The compressed bank uses one row per literal local word. Its fields are the
number of blocks, insertion cut in sites (0 for an ordinary word), block
ranks, number of front moves, then both signed words. Ranks are zero-based
lexicographic ranks in S_6. Every stored word is checked before use.
"""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import gzip

from verify_triple_tiles import shadow
from wrapped4_permuted_blocks import local_six


ORDERS = tuple(permutations(range(6)))
RANK = {p: i for i, p in enumerate(ORDERS)}
INVERSE = tuple(RANK[tuple(p.index(i) for i in range(6))] for p in ORDERS)
MIRROR = tuple(RANK[tuple(5-p[5-i] for i in range(6))] for p in ORDERS)
ODD = tuple(i for i, p in enumerate(ORDERS)
            if sum(v > w for j, v in enumerate(p) for w in p[j+1:]) % 2)
EVEN = tuple(sorted(set(range(720))-set(ODD)))
EXCEPTIONS = {(1, 120), (1, 264), (5, 120), (120, 1)}
INFINITY = 150
DATA = Path(__file__).with_name("six_block_words.txt.gz")


def encode(blocks):
    key = 0
    for b in blocks:
        key = 720*key+b
    return key


def images(blocks, cut):
    n = 6*len(blocks)
    inverse = tuple(INVERSE[a] for a in blocks)
    for shape in (blocks, inverse):
        yield encode(shape), cut
        yield encode(tuple(MIRROR[a] for a in reversed(shape))), n-cut if cut else 0


def replay(blocks, cut, split, word):
    n = 6*len(blocks)
    assert 0 <= cut < n and 0 <= split <= len(word)
    state = [6*j+v for j, a in enumerate(blocks) for v in ORDERS[a]]
    for part, rotate in ((word[:split], True), (word[split:], False)):
        for move in part:
            start = abs(move)-1
            assert 0 <= start <= n-4
            a,b,c,d = state[start:start+4]
            state[start:start+4] = (b,c,d,a) if move > 0 else (d,a,b,c)
        if rotate:
            state = state[n//2:]+state[:n//2]
    assert state == list(range(n))
    if cut:
        front = word[:split]
        inverse_back = [-v for v in reversed(word[split:])]
        assert shadow(n, cut, 1, front) <= n//2+shadow(n, cut, -1, inverse_back)
        assert shadow(n, cut, -1, front) >= -n//2+shadow(n, cut, 1, inverse_back)


class Words:
    def __init__(self):
        self.pair = bytearray([INFINITY])*(720*720)
        self.middle = bytearray([INFINITY])*(720*720)
        self.triples = {}
        self.guarded_triples = {6: {}, 12: {}}
        self.quads = {}
        self.other_cuts = {}
        self.rows = Counter()
        with gzip.open(DATA, "rt", encoding="ascii") as stream:
            for row in stream:
                width, cut, *values = map(int, row.split())
                assert width in (2, 3, 4)
                blocks = tuple(values[:width])
                assert all(0 <= a < 720 for a in blocks)
                split, *word = values[width:]
                replay(blocks, cut, split, word)
                self.rows[width, cut] += 1
                for key, site in images(blocks, cut):
                    self.record(width, key, site, len(word))

    def record(self, width, key, site, length):
        if width == 2:
            self.pair[key] = min(self.pair[key], length)
            if site == 6:
                self.middle[key] = min(self.middle[key], length)
            elif site:
                index = key, site
                self.other_cuts[index] = min(self.other_cuts.get(index, INFINITY), length)
            return
        records = self.triples if width == 3 else self.quads
        records[key] = min(records.get(key, INFINITY), length)
        if site:
            assert width == 3 and site in self.guarded_triples
            guard = self.guarded_triples[site]
            guard[key] = min(guard.get(key, INFINITY), length)


def verify():
    w = Words()
    local = local_six()
    single = [len(local[p][2])+len(local[p][3])-3 for p in ORDERS]
    for i,p in enumerate(ORDERS):
        tile = local[p]
        replay((i,), 0, len(tile[2]), tuple(tile[2])+tuple(tile[3]))
    bad = [i for i in EVEN if single[i] > 0]
    assert len(bad) == 54 and all(single[i] == 2 for i in bad)
    assert all(single[i] <= 1 for i in ODD)
    h, g = w.pair, w.middle

    for a in range(720):
        for b in range(720):
            assert h[720*a+b] <= 12+(single[a]+single[b])%2
    assert all(g[720*a+c] <= 12 for a in bad for c in bad)
    assert {(a,c) for a in ODD for c in ODD if g[720*a+c] > 12} == EXCEPTIONS

    def triple_charge(a, b, c):
        key = (720*a+b)*720+c
        return min(single[a]+h[720*b+c]-12, h[720*a+b]-12+single[c],
                   g[720*a+c]-12+single[b], w.triples.get(key, INFINITY)-27)

    def guarded_charge(a, b, c):
        # The insertion point is after b. The last three terms respectively
        # use the outer (a,c), the outer (b,c), or a literal three-block word.
        return min(h[720*a+b]-12+single[c], single[a]+single[b]+single[c],
                   g[720*a+c]-12+single[b], single[a]+g[720*b+c]-12,
                   w.guarded_triples[12].get((720*a+b)*720+c, INFINITY)-27)

    for a,b,c in product(bad, repeat=3):
        assert triple_charge(a,b,c) <= 0, (a,b,c)
    for a in ODD:
        for b in bad:
            ab = h[720*a+b]-12
            for c in ODD:
                if ab+single[c] > 0 and single[a]+h[720*b+c]-12 > 0:
                    assert triple_charge(a,b,c) <= 0, (a,b,c)

    for a,c in EXCEPTIONS:
        for b in EVEN:
            if guarded_charge(a,b,c) <= 0:
                continue
            assert (a,b,c) == (120,0,1)
            assert w.other_cuts[720*a+c, 9] <= 12
    print("Replayed the local words and verified the two-block table, all-even bases,"
          " odd-even-odd bases and four exceptional endpoint pairs.")

    expensive = [(b,o) for b in bad for o in ODD if h[720*b+o] > 12]
    for b,o in expensive:
        for u in ODD:
            if h[720*b+o]+single[u] > 12:
                assert guarded_charge(b,o,u) <= 0, ("three-block insertion",b,o,u)
    print("All bad-even, odd, odd exteriors admit an arbitrary interval at site 12.")

    def quad_charge(a,b,c,d):
        key = ((720*a+b)*720+c)*720+d
        return min(h[720*a+b]+h[720*c+d]-24, g[720*a+d]+h[720*b+c]-24,
                   triple_charge(a,b,c)+single[d], single[a]+triple_charge(b,c,d),
                   guarded_charge(a,b,d)+single[c], w.quads.get(key, INFINITY)-48)

    for a,d in EXCEPTIONS:
        for b,c in product(bad, repeat=2):
            assert quad_charge(a,b,c,d) <= 0, (a,b,c,d)
    for b,o in expensive:
        for c,u in expensive:
            assert quad_charge(b,o,c,u) <= 0, (b,o,c,u)
    print(f"All four-block bases verified, including {len(expensive)**2:,} ordered pairs"
          " of costly bad-even/odd blocks.")
    print("Literal words by (number of blocks, insertion cut)", sorted(w.rows.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    verify()
