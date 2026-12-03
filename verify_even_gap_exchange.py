"""Certify every exchange with positive even gaps of at least six intervening triples."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_bounded_twist_exchange import load
from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import SHAPES, check_word, geometry, indexed_prices, interval_price
from wrapped4_centered_seam import sharp_even
from wrapped4_general import shifted
from wrapped4_intervals import insert_physical_many
from wrapped4_triple_tiles import INVERSES, MIRRORS, parity, small


CUTS = (0,3,9,12)
COARSE = (3,1,2,0,4,5)
UNUSUAL = {(0,x,0,0,y,0) for x,y in ((3,5),(4,5),(5,3),(5,4))}
DATA = Path(__file__).with_name('even_gap_exchange_words.txt.gz')


def images(u, w):
    for invert in (False,True):
        if invert:
            v = list(INVERSES[x] for x in u)
            v[0],v[3] = v[3],v[0]
            v = tuple(v)
            z = tuple(shifted((-x for x in reversed(w)),-9,18))
        else:
            v,z = u,w
        for reflect in (False,True):
            if reflect:
                t = tuple(MIRRORS[v[-i%6]] for i in range(6))
                p = tuple(shifted(((-1 if x>0 else 1)*((15-abs(x))%18+1) for x in z),3,18))
            else:
                t,p = v,z
            yield t,p
            yield t[3:]+t[:3],tuple(shifted(p,-9,18))


@cache
def cost(a,b,j,p,q):
    def price(size,d,sign):
        if d == 0 and size >= 4 and size%2 == 0:
            return sign
        return interval_price(size,d,sign)
    return min(price(a,i,p)+price(b,j-i,q) for i in range(-3,4))


def certificates(raw_short=False):
    assert sha256(DATA.read_bytes()).hexdigest() == '6c0153f4dec6d9f0b054729842a6da53663d6db93d275ce6c5493675773143fb'
    short, _, _ = load(raw_short=True)
    pairs, counts = {}, Counter()
    with gzip.open(DATA,'rt') as file:
        for line in file:
            kind,*fields = line.split()
            if kind == 'core':
                f,e,u,*w = fields
                f,e,u,w = tuple(map(int,f)),int(e),tuple(map(int,u)),tuple(map(int,w))
                assert len(f) == 4 and set(f) <= {0,1} and all(0 <= x < 6 for x in u)
                _,y,mid = geometry(f)
                assert len(u) == len(y) and 0 < e < len(u)
                check_word(order(y,u),e,(0,3*mid),w)
                table = short[f,e]
                assert u not in table or len(w) < len(table[u])
                table[u] = w
            else:
                assert kind == 'pair'
                u,*letters = fields
                u,w = tuple(map(int,u)),tuple(map(int,letters))
                assert len(u) == 6 and len(w) <= 27
                for v,path in images(u,w):
                    check_word(order(COARSE,v),3,CUTS,path)
                    pairs[v] = path
            counts[kind] += 1
            counts[kind+' turns'] += len(w)
    expected = {(s[1],)+a+(s[4],)+b for s in UNUSUAL for a in product(range(6),repeat=2)
                for b in product(range(6),repeat=2) if parity(a) and parity(b)}
    assert pairs.keys() == expected and len(expected) == 1296
    assert counts == {'core':72,'core turns':1744,'pair':162,'pair turns':4372}
    return (short if raw_short else indexed_prices(short)),pairs


def short_cases(groups):
    eligible = []
    for p in range(4):
        bits = bytearray((len(SHAPES)+7)//8)
        for i,s in enumerate(SHAPES):
            if p//2 ^ p%2 ^ parity((s[1],s[4])):
                bits[i//8] |= 1 << (i%8)
        eligible.append(int.from_bytes(bits,'little'))
    tested = 0
    for a in (6,8,10):
        for b in (6,8,10):
            if a > b:
                continue
            residual = set()
            for p,bits in enumerate(eligible):
                tested += bits.bit_count()
                for (f,e),entries in groups.items():
                    l,r,L,R = f
                    for x,y,charge,covered in entries:
                        if charge+cost(a-r-L,b-R-l,2*e-2-sum(f),p//2^x,p%2^y) <= 1:
                            bits &= ~covered
                while bits:
                    bit = bits & -bits
                    residual.add((p,SHAPES[bit.bit_length()-1]))
                    bits -= bit
            assert residual == {(3,s) for s in UNUSUAL}
    assert tested == 559872


def odd_pair(gap):
    assert len(gap)%2 == 0 and gap[0] == gap[-1] == 0 and parity(gap)
    i = next(j for j in range(0,len(gap),2) if parity(gap[j:j+2]))
    pieces = gap[:i],gap[i:i+2],gap[i+2:]
    assert not parity(pieces[0]) and not parity(pieces[2])
    return pieces


def build(x,y,a,b,pairs):
    left,p,right = odd_pair(a)
    start,q,end = odd_pair(b)
    u = (x,)+p+(y,)+q
    intervals = []
    for cut,gap in ((3,left),(9,right),(12,start),(0,end)):
        if not gap:
            continue
        if len(gap) == 2:
            assert not parity(gap[:1]) and not parity(gap[1:])
            tile = small(gap,1)
        else:
            tile = sharp_even(gap)
        assert len(tile[2])+len(tile[3]) == 3*(len(gap)//2)**2
        intervals.append((cut,tile))
    board,path = insert_physical_many(order(COARSE,u),9,pairs[u],intervals)
    shape = end+(x,)+a+(y,)+start+q
    m,loc = len(shape),len(end)
    coarse = list(range(m))
    j = loc+1+len(a)
    coarse[loc],coarse[j] = coarse[j],coarse[loc]
    assert board == [(v+3*(m//2))%(3*m) for v in order(coarse,shape)]
    assert len(path) <= 3*(m//2)**2
    replay(board,path)
    return len(path)


def verify():
    groups,pairs = certificates()
    short_cases(groups)
    rng = Random(777)
    total = 0
    def sample(n):
        gap = [0]+[rng.randrange(6) for _ in range(n-2)]+[0]
        if not parity(gap):
            gap[1] = 0 if gap[1] in (1,2,5) else 1
        return tuple(gap)
    for i in range(108):
        s = rng.choice(sorted(UNUSUAL))
        total += build(s[1],s[4],sample(rng.choice((6,8,10,14,18))),
                       sample(rng.choice((6,8,12,16,20))),pairs)
    print('559,872 short odd contexts, four joint orders per length class. Protected six-bin words',len(pairs))
    print('108 fully labeled lifts, physical turns',total,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
