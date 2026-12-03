"""Certify exchanges with four ordinary triples on one arc and an even number on the other."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_even_gap_exchange import certificates, cost
from verify_five_run_steps import replay
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import SHAPES, check_word, geometry, indexed_prices
from wrapped4_bin_offsets import short
from wrapped4_centered_seam import sharp_even
from wrapped4_intervals import insert_physical_many
from wrapped4_triple_tiles import parity

DATA = Path(__file__).with_name('four_gap_exchange_words.txt.gz')


def exchange(k, j):
    v = list(range(k))
    v[0],v[j] = v[j],v[0]
    return v


def words(raw_short=False):
    assert sha256(DATA.read_bytes()).hexdigest() == '3899e15fc12c6655eb4679d288c3b904550a52907a469b3cf0e8a3049951c3b0'
    cores,_ = certificates(raw_short=True)
    grids,counts = {},Counter()
    with gzip.open(DATA,'rt') as file:
        for line in file:
            kind,arg1,arg2,s,*letters = line.split()
            u,w = tuple(map(int,s)),tuple(map(int,letters))
            assert all(0 <= x < 6 for x in u)
            if kind == 'core':
                f,e = tuple(map(int,arg1)),int(arg2)
                assert len(f) == 4 and set(f) <= {0,1} and 0 < e < len(u)
                _,coarse,mid = geometry(f)
                cuts = (0,3*mid)
                assert len(u) == len(coarse)
                row = cores[f,e]
                assert u not in row or len(w) < len(row[u])
                row[u] = w
            else:
                assert kind == 'grid'
                j,e = int(arg1),len(u)//2
                cuts = () if arg2 == '.' else tuple(map(int,arg2.split(',')))
                assert cuts == tuple(sorted(set(cuts))) and len(cuts) <= 2
                assert all(0 <= x < 3*len(u) and x%3 == 0 for x in cuts)
                assert len(u) in (4,6,8,10) and 0 < j < len(u)
                coarse = exchange(len(u),j)
                key = j,cuts,u
                assert key not in grids
                grids[key] = w
            check_word(order(coarse,u),e,cuts,w)
            counts[kind] += 1
            counts[kind+' turns'] += len(w)
    assert counts == {'core':359,'core turns':5607,'grid':1305,'grid turns':24201}
    return (cores if raw_short else indexed_prices(cores)),grids


def short_cases(groups):
    eligible = []
    for p in range(4):
        bits = bytearray((len(SHAPES)+7)//8)
        for i,s in enumerate(SHAPES):
            if p//2 ^ p%2 ^ parity((s[1],s[4])):
                bits[i//8] |= 1 << (i%8)
        eligible.append(int.from_bytes(bits,'little'))
    remaining,tested = [],0
    for b in (4,6,8,10):
        for p,bits in enumerate(eligible):
            tested += bits.bit_count()
            for (flags,e),prices in groups.items():
                l,r,L,R = flags
                net = 2*e-2-sum(flags)
                for pa,pb,charge,covered in prices:
                    if charge+cost(4-r-L,b-R-l,net,p//2^pa,p%2^pb) <= 1:
                        bits &= ~covered
            while bits:
                pick = bits & -bits
                remaining.append((b,p,SHAPES[pick.bit_length()-1]))
                bits -= pick
    assert tested == 373248
    assert Counter(b for b,p,s in remaining) == {4:1620,6:65,8:65,10:70}
    return remaining


@cache
def sides(n,sign,observed):
    result = []
    for prefix,suffix in product(range(3),repeat=2):
        count = n-prefix-suffix
        if count%2:
            continue
        keep = observed[:prefix]+(observed[4-suffix:] if suffix else ())
        p = sign^parity(keep)
        if count == 0:
            if p:
                continue
            charge = 0
        elif count == 2 and n == 4:
            tile = short(observed[prefix:4-suffix],1)
            charge = len(tile[2])+len(tile[3])-3
        elif count == 2:
            charge = 2-p
        else:
            charge = p
        result.append((keep,prefix,count,charge))
    return result


def covering(b,p,s,A,B,grids):
    for left,i,a,pa in sides(4,p//2,A):
        for right,t,c,pb in sides(b,p%2,B):
            j = 1+len(left)
            u = (s[1],)+left+(s[4],)+right
            k = len(u)
            ca,cb = 3*(1+i),3*((j+1+t)%k)
            cuts = tuple(sorted(([ca] if a else [])+([cb] if c else [])))
            key = j,cuts,u
            if key in grids and len(grids[key])+pa+pb <= 3*(k//2)**2+1:
                return key,((ca,i,a,pa),(cb,t,c,pb))
    raise AssertionError((b,p,s,A,B))


def lift(b,p,s,A,B,grids,rng):
    # At ten and above no charge changes when additional pairs of triples are inserted.
    if b==10:
        b += 2*rng.randrange(9)
    middle = tuple(rng.randrange(6) for _ in range(b-4))
    if parity(B+middle) != p%2:
        assert middle
        middle = ((1 if not parity(middle[:1]) else 0),)+middle[1:]
    gap = B[:2]+middle+B[2:]
    assert parity(A)==p//2 and parity(gap)==p%2
    key,slots = covering(b,p,s,A,B,grids)
    j,cuts,u = key
    inserts,parts = [],{}
    for (cut,start,length,charge),original in zip(slots,(A,gap)):
        if not length:
            continue
        part = original[start:start+length]
        tile = short(part,1) if length==2 else sharp_even(part)
        assert len(tile[2])+len(tile[3]) <= 3*(length//2)**2+charge
        parts[cut//3] = part
        inserts.append((cut,tile))
    k = len(u)
    board,path = insert_physical_many(order(exchange(k,j),u),3*(k//2),grids[key],inserts)
    orders,marked = [],[]
    for i,x in enumerate(u):
        orders.extend(parts.get(i,()))
        if i in (0,j):
            marked.append(len(orders))
        orders.append(x)
    i,j = marked
    assert tuple(orders[i:]+orders[:i]) == (s[1],)+A+(s[4],)+gap
    m = len(orders)
    coarse = list(range(m))
    coarse[i],coarse[j] = coarse[j],coarse[i]
    assert board == [(x+3*(m//2))%(3*m) for x in order(coarse,orders)]
    assert len(path) <= 3*(m//2)**2+1
    replay(board,path)
    return len(path)


def verify():
    groups,grids = words()
    contexts = short_cases(groups)
    counts,examples,turns,rng = Counter(),0,0,Random(778)
    for b,p,s in contexts:
        for x,y,v,w in product(range(6),repeat=4):
            A,B = (s[2],x,y,s[3]),(s[5],v,w,s[0])
            if parity(A)!=p//2 or (b==4 and parity(B)!=p%2):
                continue
            covering(b,p,s,A,B,grids)
            counts[b] += 1
            if counts[b]%3793 == 1:
                turns += lift(b,p,s,A,B,grids,rng)
                examples += 1
    assert counts == {4:524880,6:42120,8:42120,10:45360}
    print('373,248 short contexts, 1,820 refined. Four-bin gap completions',dict(counts))
    print('1,664 words, 29,808 turns. Full labeled replays',examples,'turns',turns,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
