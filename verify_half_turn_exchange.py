"""Bound the even half-turn with one exchanged pair of arbitrary twisted triple bins."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import (
    ALL, SHAPES, check_word, exterior_quota, geometry, indexed_prices, interval_word,
)
from verify_odd_nonlocal_exchange import choices, complete_example, observed_orders, read_words
from wrapped4_intervals import insert_physical_many
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('half_turn_exchange_words.txt.gz')


def certificates(raw_short=False):
    assert sha256(DATA.read_bytes()).hexdigest() == 'ff4a27fada3a0cd6f00ed1fc7f9ca17235f9a073354b33b7b98a3a01e8d64353'
    short, _, _ = read_words(raw_short=True)
    outer, grid, turns = {}, {}, Counter()
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for line in file:
            kind, *fields = line.split()
            if kind == 'core':
                flags, e, digits, *letters = fields
                flags, e = tuple(map(int, flags)), int(e)
                assert len(flags) == 4 and set(flags) <= {0, 1}
                _, coarse, mid = geometry(flags)
                cuts = (0, 3*mid)
            elif kind == 'outer':
                i, j, c, e, digits, *letters = fields
                i, j, e = int(i), int(j), int(e)
                cuts = tuple(map(int, c.split(',')))
                assert len(digits) in (7,8)
            else:
                assert kind == 'grid'
                j, c, digits, *letters = fields
                i, j, e = 0, int(j), len(digits)//2
                cuts = tuple(map(int, c.split(','))) if c != '.' else ()
                assert len(digits) in (4,6,8,10)
            u, w = tuple(map(int, digits)), tuple(map(int, letters))
            k = len(u)
            assert all(0 <= x < 6 for x in u) and 0 < e < k
            if kind != 'core':
                assert 0 <= i < j < k and cuts == tuple(sorted(set(cuts)))
                assert len(cuts) <= 2 and all(c%3 == 0 and 0 <= c < 3*k for c in cuts)
                coarse = list(range(k))
                coarse[i], coarse[j] = coarse[j], coarse[i]
            assert len(coarse) == k
            check_word(order(coarse, u), e, cuts, w)
            if kind == 'core':
                table = short[flags,e]
                assert u not in table or len(w) < len(table[u])
                table[u] = w
            else:
                table, key = (outer, (i,j,cuts,e,u)) if kind == 'outer' else (grid, (j,cuts,u))
                assert key not in table
                table[key] = w
            turns[kind] += len(w)
    assert turns == {'core': 2830, 'outer': 113173, 'grid': 7625}
    return (short if raw_short else indexed_prices(short)), outer, grid


def short_remaining(groups):
    difficult, tested = [], 0
    for a in range(4,14):
        for b in range(a,14):
            if (a+b)%2:
                continue
            for p, q in product(range(2), repeat=2):
                covered = 0
                tested += len(SHAPES)
                for (flags,e), entries in groups.items():
                    l,r,L,R = flags
                    k = 2+sum(flags)
                    for da,db,charge,bits in entries:
                        cost,_ = exterior_quota(a-r-L,b-R-l,2*e-k,p^da,q^db)
                        if charge+cost <= 2:
                            covered |= bits
                unseen = ALL ^ covered
                while unseen:
                    bit = unseen & -unseen
                    difficult.append((a,b,2*p+q,SHAPES[bit.bit_length()-1]))
                    unseen -= bit
    assert len(difficult) == 385
    return tested, difficult


@cache
def grid_gap(size, sign, ends):
    options = []
    for head, tail in product(range(3), repeat=2):
        left = size-head-tail
        if left < 0 or left%4:
            continue
        kept = ends[:head]+(ends[-tail:] if tail else ())
        residual_sign = sign ^ parity(kept)
        if left or not residual_sign:
            options.append((kept, head, left, residual_sign))
    return options


def grid_choice(context, ends, words, allowance=2):
    a,b,p,s = context
    left = grid_gap(a, p//2, (s[2],)+ends[:2]+(s[3],))
    right = grid_gap(b, p%2, (s[5],)+ends[2:]+(s[0],))
    for g,h,A,pa in left:
        for r,t,B,pb in right:
            j = 1+len(g)
            u = (s[1],)+g+(s[4],)+r
            k = len(u)
            ca, cb = 3*(1+h), 3*((j+1+t)%k)
            cuts = tuple(sorted(([ca] if A else [])+([cb] if B else [])))
            key = j,cuts,u
            if key in words and len(words[key])-3*(k*k//4)+pa+pb <= allowance:
                return key, ((ca,A,pa),(cb,B,pb))
    return None


def grid_example(entry, words, rng, allowance=2):
    key, slots = entry
    j, _, u = key
    k = len(u)
    coarse = list(range(k))
    coarse[0], coarse[j] = coarse[j], coarse[0]
    gaps, intervals = {}, []
    for cut, size, sign in slots:
        if not size:
            continue
        assert size%4 == 0 and cut//3 not in gaps
        part = [rng.choice((0,3,4)) for _ in range(size)]
        if sign:
            part[rng.randrange(size)] = rng.choice((1,2,5))
        tile = interval_word(tuple(part), 0)
        assert len(tile[2])+len(tile[3])-3*(size*size//4) <= sign
        intervals.append((cut,tile))
        gaps[cut//3] = part
    board, path = insert_physical_many(order(coarse,u), 3*(k//2), words[key], intervals)
    shape, position = [], []
    for i, x in enumerate(u):
        shape.extend(gaps.get(i, ()))
        position.append(len(shape))
        shape.append(x)
    m = len(shape)
    full = list(range(m))
    x,y = position[0],position[j]
    full[x],full[y] = full[y],full[x]
    assert board == [(v+3*(m//2))%(3*m) for v in order(full,shape)]
    assert len(path) <= 3*(m*m//4)+allowance
    replay(board,path)
    return len(path)


def verify():
    groups, words, grid = certificates()
    tested, raw = short_remaining(groups)
    expanded = {(A,B,p,s) for a,b,p,s in raw
                for A in ((a,a+4) if a in (10,11) else (a,))
                for B in ((b,b+4) if b in (10,11) else (b,))}
    assert len(expanded) == 1140
    counts = Counter()
    rng = Random(772)
    for index, context in enumerate(sorted(expanded)):
        a,b,p,s = context
        tables = []
        successful = None
        for k in (7,8):
            table = choices(context,k,words,imbalance=0,allowance=2)
            tables.append(table)
            successful = next((f for f in table.values() if all(f.values())),None)
            if successful is not None:
                counts[k] += 1
                break
        if successful is not None:
            if index%23 == 0:
                entry = rng.choice(list(successful.values()))
                counts['examples'] += 1
                counts['example turns'] += complete_example(entry,words,rng,imbalance=0,extra=1)
            continue
        counts['joint contexts'] += 1
        for ends in product(range(6), repeat=4):
            if (a==4 and parity(s[2:4]+ends[:2]) != p//2) or (b==4 and parity((s[5],s[0])+ends[2:]) != p%2):
                continue
            counts['joint assignments'] += 1
            covered = any(family.get(observed_orders(plan,ends,a,b))
                          for table in tables for plan,family in table.items())
            if not covered:
                entry = grid_choice(context,ends,grid)
                assert entry is not None, (context,ends)
                counts['grid assignments'] += 1
                if counts['grid assignments']%397 == 1:
                    counts['examples'] += 1
                    counts['example turns'] += grid_example(entry,grid,rng)
    assert tested == 5598720
    assert counts == {7:1004, 8:39, 'joint contexts':97, 'joint assignments':77760,
                      'grid assignments':20213, 'examples':98, 'example turns':43809}
    print('Short half-turn contexts',tested,'beyond short words',len(raw),'refined',len(expanded),flush=True)
    print('Protected words from 172 short, 2,917 enlarged and 236 grid records. Joint checks',dict(counts))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
