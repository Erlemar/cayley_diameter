"""Check all separated coarse exchanges two bins away from balanced band lengths."""
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from wrapped4_bin_offsets import rooted, short
from wrapped4_growth import cut_bounds, envelope
from wrapped4_intervals import concatenate, insert_physical_many
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('nonlocal_twisted_bin_words.txt.gz')
CHECKSUM = '36bc076546577301e0e9ba20241007f44ccb8c8d758a7f81665f1898fd2a822d'
SHAPES = tuple(product(range(6), repeat=6))
ALL = (1 << len(SHAPES))-1


@cache
def interval_price(size, imbalance, p):
    j = abs(imbalance)
    if size < 2 or size < j or (size-j) % 2:
        return 100
    if j <= 1:
        return p if 4 <= size <= 7 or size % 4 == 0 else 2-p
    if j == 2:
        if size == 2:
            return 6-p
        return 4-p if size <= 6 else 2+p
    if j == 3:
        return 8-p if size <= 5 else 6-p
    return 100


def interval_word(shape, j):
    """Construct the ordinary interval used in the physical checks, at either sign."""
    size = len(shape)
    e = (size-j)//2
    if abs(j) <= 1:
        if size % 4 == 0:
            from wrapped4_centered_seam import sharp_even
            return sharp_even(shape)
        return rooted(shape, e)
    if j < 0:
        # Reflecting the labels and linear moves gives the complementary quota.
        from wrapped4_triple_tiles import MIRRORS
        inverse = tuple(MIRRORS[s] for s in reversed(shape))
        _, b, front, back = interval_word(inverse, -j)
        n = 3*size
        def reflected(w):
            return [-(1 if a > 0 else -1)*(n-abs(a)-2) for a in w]
        return order(range(size), shape), n-b, reflected(front), reflected(back)
    if (size, j) in ((2, 2), (3, 3), (4, 2)):
        return short(shape, e)
    if size == 6 and j == 2:
        return concatenate([rooted(shape[:3], 1), rooted(shape[3:], 1)])
    if j == 2:
        return concatenate([rooted(shape[:5], 2), rooted(shape[5:], (size-6)//2)])
    if size == 5:
        return concatenate([short(shape[:2], 0), rooted(shape[2:], 1)])
    return concatenate([short(shape[:4], 1), rooted(shape[4:], (size-5)//2)])


def geometry(flags):
    l, r, L, R = flags
    indices = tuple(i for i, take in enumerate((l, 1, r, L, 1, R)) if take)
    mid = 1+l+r
    v = list(range(len(indices)))
    a, b = l, mid+L
    v[a], v[b] = v[b], v[a]
    return indices, tuple(v), mid


def check_word(relative, e, cuts, word):
    n = len(relative)
    replay([(x+3*e) % n for x in relative], word)
    bounds = envelope(n, word)
    for d in cuts:
        lo, hi = cut_bounds(bounds, d)
        assert d+3*e-n <= lo <= hi <= d+3*e


def verify_words():
    assert sha256(DATA.read_bytes()).hexdigest() == CHECKSUM
    words = defaultdict(dict)
    turns = Counter()
    with gzip.open(DATA, 'rt', encoding='ascii') as source:
        for line in source:
            flags, e, u, *letters = line.split()
            flags, e, u = tuple(map(int, flags)), int(e), tuple(map(int, u))
            assert len(flags) == 4 and set(flags) <= {0, 1}
            _, v, mid = geometry(flags)
            k = len(v)
            assert len(u) == k and 0 < e < k and all(0 <= x < 6 for x in u)
            word = tuple(map(int, letters))
            check_word(order(v, u), e, (0, 3*mid), word)
            assert u not in words[flags, e]
            words[flags, e][u] = word
            turns[k] += len(word)
    assert sum(map(len, words.values())) == 23281 and sum(turns.values()) == 228487
    return words


def indexed_prices(words):
    groups = {}
    width = (len(SHAPES)+7)//8
    for (flags, e), table in words.items():
        l, r, L, R = flags
        indices, _, _ = geometry(flags)
        k = len(indices)
        rows = defaultdict(lambda: bytearray(width))
        for i, s in enumerate(SHAPES):
            u = tuple(s[j] for j in indices)
            word = table.get(u)
            if word is None:
                continue
            p = parity(s[2:3]*r+s[3:4]*L)
            q = parity(s[5:6]*R+s[0:1]*l)
            charge = len(word)-3*e*(k-e)
            rows[p, q, charge][i//8] |= 1 << (i % 8)
        groups[flags, e] = [(p, q, c, int.from_bytes(bits, 'little'))
                             for (p, q, c), bits in rows.items()]
    return groups


@cache
def exterior_quota(a, b, net, p, q):
    return min((interval_price(a, j, p)+interval_price(b, net-j, q), j)
               for j in range(-3, 4))


def example(flags, e, word, s, a, b, net, p, q, rng):
    # Vary internal even orders and use one odd bin if the prescribed gap is odd.
    # This also gives a literal sharp word on every four-divisible ordinary gap.
    def sample(size, sign):
        part = [rng.choice((0, 3, 4)) for _ in range(size)]
        if sign:
            part[rng.randrange(size)] = rng.choice((1, 2, 5))
        return tuple(part)
    _, j = exterior_quota(a, b, net, p, q)
    gap_a, gap_b = sample(a, p), sample(b, q)
    first, second = interval_word(gap_a, j), interval_word(gap_b, net-j)
    for tile, imbalance, sign in ((first, j, p), (second, net-j, q)):
        k, offset = len(tile[0])//3, tile[1]//3
        assert k-2*offset == imbalance
        assert len(tile[2])+len(tile[3])-3*offset*(k-offset) <= interval_price(k, imbalance, sign)
    indices, v, mid = geometry(flags)
    local = order(v, tuple(s[j] for j in indices))
    full, path = insert_physical_many(local, 3*e, word, [(0, second), (3*mid, first)])
    # Reconstruct the absolute board independently, starting at the second gap.
    raw = gap_b+tuple(s[j] for j in indices[:mid])+gap_a+tuple(s[j] for j in indices[mid:])
    m = len(raw)
    coarse = list(range(m))
    x = b+flags[0]
    y = b+mid+a+flags[2]
    coarse[x], coarse[y] = coarse[y], coarse[x]
    t = e+first[1]//3+second[1]//3
    assert full == [(z+3*t) % (3*m) for z in order(coarse, raw)]
    assert len(path) <= ((3*m)**2//4+4)//3
    replay(full, path)
    return len(path)


def verify():
    words = verify_words()
    groups = indexed_prices(words)
    rng = Random(765)
    counts = Counter()
    for a in range(3, 14):
        for b in range(a, 14):
            if (a+b) % 2 or (a, b) == (3, 3):
                continue
            for pa, pb in product(range(2), repeat=2):
                short = covered = 0
                test_index = rng.randrange(len(SHAPES))
                for (flags, e), prices in groups.items():
                    l, r, L, R = flags
                    k = 2+sum(flags)
                    A, B = a-r-L, b-R-l
                    net = 2-k+2*e
                    for da, db, cost, members in prices:
                        p, q = pa ^ da, pb ^ db
                        exterior, _ = exterior_quota(A, B, net, p, q)
                        if cost+exterior > 4:
                            continue
                        if k <= 4:
                            short |= members
                        if (members >> test_index) & 1 and not (covered >> test_index) & 1:
                            s = SHAPES[test_index]
                            indices, _, _ = geometry(flags)
                            u = tuple(s[i] for i in indices)
                            counts['turns'] += example(flags, e, words[flags, e][u], s,
                                                      A, B, net, p, q, rng)
                            counts['words'] += 1
                        covered |= members
                assert covered == ALL, (a, b, pa, pb, (ALL ^ covered).bit_count())
                counts['contexts'] += len(SHAPES)
                counts['long'] += (ALL ^ short).bit_count()
    assert counts['long'] == 233 and counts['words'] == 140
    assert counts['contexts'] == 6531840
    print('Two-cut words', sum(map(len, words.values())), 'turns', 228487, flush=True)
    print('All imbalance-two gap contexts', dict(counts), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
