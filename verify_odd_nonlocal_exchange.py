"""Verify arbitrary separated triple exchanges on odd-bin circles at the two central rotations."""
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import (
    ALL, SHAPES, check_word, exterior_quota, geometry, indexed_prices, interval_price,
    interval_word, verify_words,
)
from wrapped4_intervals import insert_physical_many
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('odd_nonlocal_twisted_words.txt.gz')
CHECKSUM = '948cb5b1283446a135a59b4d23d3279ce8a73fc30eda8ae43b559f043f6324e2'


def read_words(raw_short=False):
    assert sha256(DATA.read_bytes()).hexdigest() == CHECKSUM
    short = verify_words()
    long = {}
    turns = Counter()
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for row in file:
            typ, *fields = row.split()
            if typ == 'core':
                f, e, symbols, *letters = fields
                f, e, u = tuple(map(int, f)), int(e), tuple(map(int, symbols))
                _, v, mid = geometry(f)
                assert len(f) == 4 and set(f) <= {0, 1} and len(v) == len(u)
                cuts = (0, 3*mid)
                table, key = short[f, e], u
            else:
                assert typ == 'outer'
                i, j, seams, e, symbols, *letters = fields
                i, j, e = int(i), int(j), int(e)
                cuts, u = tuple(map(int, seams.split(','))), tuple(map(int, symbols))
                k = len(u)
                assert k in (7, 8) and 0 <= i < j < k
                assert cuts == tuple(sorted(set(cuts))) and 1 <= len(cuts) <= 2
                assert all(c % 3 == 0 and 0 <= c < 3*k for c in cuts)
                v = list(range(k))
                v[i], v[j] = v[j], v[i]
                table, key = long, (i, j, cuts, e, u)
            assert all(0 <= z < 6 for z in u) and 0 < e < len(u)
            word = tuple(map(int, letters))
            assert key not in table or (typ == 'core' and len(word) < len(table[key]))
            check_word(order(v, u), e, cuts, word)
            table[key] = word
            turns[typ] += len(word)
    return (short if raw_short else indexed_prices(short)), long, turns


def short_contexts(groups):
    remaining = []
    total = 0
    for a in range(3, 14):
        for b in range(a, 14):
            if (a+b) % 2 == 0 or a+b+2 in (9, 11):
                continue
            for p, q in product(range(2), repeat=2):
                total += len(SHAPES)
                covered = 0
                for (flags, e), prices in groups.items():
                    l, r, L, R = flags
                    k = 2+sum(flags)
                    for da, db, charge, bits in prices:
                        cost, _ = exterior_quota(a-r-L, b-R-l, 1-k+2*e, p ^ da, q ^ db)
                        if cost+charge <= 2:
                            covered |= bits
                unseen = ALL ^ covered
                while unseen:
                    low = unseen & -unseen
                    unseen -= low
                    remaining.append((a, b, 2*p+q, SHAPES[low.bit_length()-1]))
    assert total == 5038848
    return remaining


@cache
def gap_cost(size, j, p):
    if size == 0:
        return 0 if j == 0 and p == 0 else 100
    return interval_price(size, j, p)


@cache
def gap_pair(a, b, net, p, q):
    return min((gap_cost(a, j, p)+gap_cost(b, net-j, q), j) for j in range(-3, 4))


@cache
def plans(a, b, k):
    # Numbers of extra retained bins at the beginning and end of the two gaps.
    result = []
    for x, y, z, t in product(range(k-5), repeat=4):
        if x+y+z+t != k-6:
            continue
        A, B = a-2-x-y, b-2-z-t
        if min(A, B) < 0 or A == 1 or B == 1:
            continue
        if (A == 0 and y) or (B == 0 and t):
            continue
        result.append((x, y, z, t))
    return result


def choices(context, k, words, imbalance=1, allowance=2):
    a, b, p, s = context
    result = {}
    for plan in plans(a, b, k):
        x, y, z, t = plan
        A, B = a-2-x-y, b-2-z-t
        mid = t+3+x
        i, j = t+1, t+4+x+y
        cuts = tuple(sorted(([3*mid] if A else [])+([0] if B else [])))
        family = {}
        for extra in product(range(6), repeat=k-6):
            head, tail = extra[:x], extra[x:x+y]
            first, last = extra[x+y:x+y+z], extra[x+y+z:]
            pa = (p//2) ^ parity(s[2:4]+head+tail)
            pb = (p%2) ^ parity((s[5], s[0])+first+last)
            if (A == 0 and pa) or (B == 0 and pb):
                continue
            u = last+s[:3]+head+tail+s[3:]+first
            family[extra] = None
            for e in range(1, k):
                key = i, j, cuts, e, u
                if key not in words:
                    continue
                net = imbalance-k+2*e
                fee, ja = gap_pair(A, B, net, pa, pb)
                if len(words[key])-3*e*(k-e)+fee <= allowance:
                    family[extra] = (key, mid, A, B, ja, net-ja, pa, pb)
                    break
        assert family
        result[plan] = family
    return result


def complete_example(entry, words, rng, imbalance=1, extra=0):
    key, mid, A, B, ja, jb, pa, pb = entry
    i, j, _, e, u = key
    k = len(u)
    v = list(range(k))
    v[i], v[j] = v[j], v[i]
    gaps = []
    intervals = []
    for d, size, gap_imbalance, p in ((3*mid, A, ja, pa), (0, B, jb, pb)):
        part = [rng.choice((0, 3, 4)) for _ in range(size)]
        if p:
            part[rng.randrange(size)] = rng.choice((1, 2, 5))
        gaps.append(tuple(part))
        if size:
            tile = interval_word(tuple(part), gap_imbalance)
            intervals.append((d, tile))
    board, path = insert_physical_many(order(v, u), 3*e, words[key], intervals)
    raw = gaps[1]+u[:mid]+gaps[0]+u[mid:]
    m = len(raw)
    positions = [B+s+(A if s >= mid else 0) for s in range(k)]
    x, y = positions[i], positions[j]
    coarse = list(range(m))
    coarse[x], coarse[y] = coarse[y], coarse[x]
    t = e+(A-ja)//2+(B-jb)//2
    assert m-2*t == imbalance and board == [(x+3*t) % (3*m) for x in order(coarse, raw)]
    assert len(path) <= ((3*m)**2//4+4)//3+extra
    replay(board, path)
    return len(path)


def observed_orders(plan, ends, a, b):
    actual = []
    for i, width in enumerate(plan):
        if width == 1:
            actual.append(ends[i])
        if width == 2:
            # Both remaining bins in a gap of original length four are known.
            if i == 0 and a == 4:
                actual.extend(ends[:2])
            elif i == 2 and b == 4:
                actual.extend(ends[2:])
            else:
                return None
    return tuple(actual)


def verify():
    groups, words, turns = read_words()
    remaining = short_contexts(groups)
    # With up to four bins removed from one gap, lengths 10 and 11 can leave
    # a six- or seven-bin small interval. Also check their larger representatives.
    refined = {(A, B, p, s) for a, b, p, s in remaining
               for A in ((a, a+4) if a in (10, 11) else (a,))
               for B in ((b, b+4) if b in (10, 11) else (b,))}
    unresolved = []
    rng = Random(766)
    counts = Counter()
    for position, context in enumerate(sorted(refined)):
        table = choices(context, 7, words)
        successful = next((family for family in table.values() if all(family.values())), None)
        if successful is None:
            unresolved.append((context, table))
        elif position % 13 == 0:
            entry = rng.choice(list(successful.values()))
            counts['example turns'] += complete_example(entry, words, rng)
            counts['examples'] += 1

    for (a, b, p, s), seven in unresolved:
        assert min(a, b) >= 4
        eight = choices((a, b, p, s), 8, words)
        for ends in product(range(6), repeat=4):
            if a == 4 and parity(s[2:4]+ends[:2]) != p//2:
                continue
            if b == 4 and parity((s[5], s[0])+ends[2:]) != p%2:
                continue
            entries = [family.get(observed_orders(plan, ends, a, b))
                       for plan, family in seven.items()]
            if not any(entries):
                entries = [family.get(observed_orders(plan, ends, a, b))
                           for plan, family in eight.items()]
                counts['eight'] += 1
            assert any(entries), (a, b, p, s, ends)
            counts['end assignments'] += 1
            if counts['end assignments'] % 79 == 0:
                counts['example turns'] += complete_example(next(x for x in entries if x), words, rng)
                counts['examples'] += 1
    assert (len(remaining), len(refined), len(unresolved)) == (1107, 1314, 2)
    assert turns == {'core': 14814, 'outer': 122430}
    assert counts['end assignments'] == 1944 and counts['eight'] == 243
    print('Remaining six-bin contexts', len(remaining), 'refined by actual gap sizes', len(refined),
          'requiring joint choices', len(unresolved), flush=True)
    print('Additional literal turns', dict(turns), 'final checks', dict(counts), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
