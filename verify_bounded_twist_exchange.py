"""Verify the sharp diameter cap for 27 internal-order pairs in an exchanged pair of triples."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_four_twisted_bin_patch import order
from verify_half_turn_exchange import certificates, grid_choice, grid_example
from verify_nonlocal_twisted_bins import SHAPES, check_word, exterior_quota, geometry, indexed_prices
from verify_odd_nonlocal_exchange import choices, complete_example
from wrapped4_triple_tiles import parity


DATA = Path(__file__).with_name('bounded_twist_exchange_words.txt.gz')


def load(raw_short=False):
    assert sha256(DATA.read_bytes()).hexdigest() == '8bc5a160b9931d7355db962e0b1d76a5410337d188e28f1fa0f565ea32bac3c9'
    short, _, _ = certificates(raw_short=True)
    outer, grid, counts, turns = {}, {}, Counter(), Counter()
    with gzip.open(DATA,'rt') as file:
        for line in file:
            kind,*fields = line.split()
            if kind == 'core':
                f,e,s,*w = fields
                flags,e = tuple(map(int,f)),int(e)
                assert len(flags) == 4 and set(flags) <= {0,1}
                _,coarse,mid = geometry(flags)
                cuts = (0,3*mid)
            elif kind == 'outer':
                i,j,c,e,s,*w = fields
                i,j,e = int(i),int(j),int(e)
                cuts = tuple(map(int,c.split(',')))
                assert len(s) == 7
            else:
                assert kind == 'grid'
                j,c,s,*w = fields
                i,j,e = 0,int(j),len(s)//2
                cuts = tuple(map(int,c.split(',')))
                assert len(s) == 8
            u,w = tuple(map(int,s)),tuple(map(int,w))
            assert all(0 <= x < 6 for x in u) and 0 < e < len(u)
            if kind != 'core':
                assert 0 <= i < j < len(u)
                assert cuts == tuple(sorted(set(cuts))) and 1 <= len(cuts) <= 2
                assert all(c%3 == 0 and 0 <= c < 3*len(u) for c in cuts)
                coarse = list(range(len(u)))
                coarse[i],coarse[j] = coarse[j],coarse[i]
            assert len(coarse) == len(u)
            check_word(order(coarse,u),e,cuts,w)
            if kind == 'core':
                table = short[flags,e]
                assert u not in table or len(w) < len(table[u])
                table[u] = w
            else:
                key, table = ((i,j,cuts,e,u),outer) if kind == 'outer' else ((j,cuts,u),grid)
                assert key not in table
                table[key] = w
            counts[kind] += 1
            turns[kind] += len(w)
    assert counts == {'core':2959,'outer':8736,'grid':2586}
    assert turns == {'core':45784,'outer':293860,'grid':121344}
    return (short if raw_short else indexed_prices(short)),outer,grid


def short_cases(groups):
    eligible = []
    for sign in range(4):
        bits = bytearray((len(SHAPES)+7)//8)
        for i,s in enumerate(SHAPES):
            u,v = s[1],s[4]
            if (u == 0 or v == 0 or (u != 5 and v != 5)) and (sign//2 ^ sign%2 ^ parity((u,v))):
                bits[i//8] |= 1 << (i%8)
        eligible.append(int.from_bytes(bits,'little'))
    raw, tested = [],0
    for a in range(4,14):
        for b in range(a,14):
            if (a+b)%2:
                continue
            for sign, bits in enumerate(eligible):
                tested += bits.bit_count()
                for (f,e), prices in groups.items():
                    l,r,L,R = f
                    for dp,dq,charge,covered in prices:
                        cost,_ = exterior_quota(a-r-L,b-R-l,2*e-2-sum(f),sign//2^dp,sign%2^dq)
                        if cost+charge <= 1:
                            bits &= ~covered
                while bits:
                    low = bits & -bits
                    raw.append((a,b,sign,SHAPES[low.bit_length()-1]))
                    bits -= low
    assert tested == 2099520 and len(raw) == 1690
    return raw


def verify():
    groups,outer,grid = load()
    raw = short_cases(groups)
    expanded = {(A,B,p,s) for a,b,p,s in raw for A in ((a,a+4) if a in (10,11) else (a,))
                for B in ((b,b+4) if b in (10,11) else (b,))}
    assert len(expanded) == 6120
    rng, counts, remaining = Random(776), Counter(), set()
    for i,ctx in enumerate(sorted(expanded)):
        plans = choices(ctx,7,outer,imbalance=0,allowance=1)
        good = next((family for family in plans.values() if all(family.values())),None)
        if good is None:
            remaining.add(ctx)
        elif i%79 == 0:
            counts['examples'] += 1
            counts['turns'] += complete_example(rng.choice(list(good.values())),outer,rng,imbalance=0)
    signatures = {(p,s) for a,b,p,s in remaining}
    assert len(signatures) == 58
    assert remaining == {(a,b,p,s) for a,b in product((11,15),repeat=2) for p,s in signatures}
    for p,s in sorted(signatures):
        for ends in product(range(6),repeat=4):
            # A length congruent to three needs exactly three of the four observed bins.
            # All lengths here are at least eleven, so the two cuts always remain distinct.
            entry = grid_choice((11,11,p,s),ends,grid,allowance=1)
            assert entry is not None
            counts['joint'] += 1
            if counts['joint']%1381 == 1:
                a,b = rng.choice((11,15,19)),rng.choice((11,15,19))
                entry = grid_choice((a,b,p,s),ends,grid,allowance=1)
                counts['examples'] += 1
                counts['turns'] += grid_example(entry,grid,rng,allowance=1)
    assert counts['joint'] == 75168
    print('27 exchanged-order pairs, 2,099,520 odd contexts, 6,120 refined, 232 requiring two gaps.')
    print('Literal words 14,281, physical turns 460,988. Enlargements',dict(counts),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
