"""Certify half-turn exchanges across odd gaps using a centered host and two ordinary intervals."""
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_even_gap_exchange import COARSE, CUTS, DATA as PAIR_DATA, UNUSUAL, cost, images
from verify_five_run_steps import replay
from verify_four_gap_exchange import exchange,words as preceding_words
from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import SHAPES, check_word, geometry, indexed_prices
from wrapped4_bin_offsets import short
from wrapped4_centered_seam import sharp_even
from wrapped4_intervals import concatenate,insert_physical_many
from wrapped4_triple_tiles import labels,parity,small


LIBRARIES = {
    'long': ('6d390a7d8629e8d4a9aa8c4ded7570bd96f006d74c92a8a3b31f606a0e72f7be',45,610,545,15067),
    'five': ('70a6aef0a47ebfd0a01d0c22d89bf47c5fdad1c230439c9a4579f8cd77598f93',17,272,691,18396),
}


def read_library(part,base):
    path = Path(__file__).with_name('odd_gap_'+part+'_words.txt.gz')
    digest,nc,tc,ng,tg = LIBRARIES[part]
    assert sha256(path.read_bytes()).hexdigest() == digest
    short_words = {key:dict(value) for key,value in base.items()}
    grid,counts = {},Counter()
    with gzip.open(path,'rt') as file:
        for line in file:
            kind,t,c,s,*letters = line.split()
            u,w = tuple(map(int,s)),tuple(map(int,letters))
            assert all(0<=v<6 for v in u)
            if kind == 'core':
                flags,e = tuple(map(int,t)),int(c)
                assert len(flags)==4 and set(flags)<={0,1} and 0<e<len(u)
                _,y,mid = geometry(flags)
                cuts = (0,3*mid)
                entries = short_words[flags,e]
                assert u not in entries or len(w)<len(entries[u])
                entries[u] = w
            else:
                assert kind == 'grid'
                j,e = int(t),len(u)//2
                cuts = tuple(map(int,c.split(','))) if c!='.' else ()
                assert cuts==tuple(sorted(set(cuts))) and len(cuts)<=2
                assert all(0<=v<3*len(u) and v%3==0 for v in cuts)
                assert len(u) in (4,6,8,10,12) and 0<j<len(u)
                y = exchange(len(u),j)
                key = j,cuts,u
                assert key not in grid
                grid[key] = w
            assert len(y)==len(u)
            check_word(order(y,u),e,cuts,w)
            counts[kind] += 1
            counts[kind+' turns'] += len(w)
    assert counts == {'core':nc,'core turns':tc,'grid':ng,'grid turns':tg}
    return indexed_prices(short_words),grid


def short_contexts(part,groups):
    eligible = []
    for p in range(4):
        bits = bytearray((len(SHAPES)+7)//8)
        for i,s in enumerate(SHAPES):
            if p//2 ^ p%2 ^ parity((s[1],s[4])):
                bits[i//8] |= 1<<(i%8)
        eligible.append(int.from_bytes(bits,'little'))
    raw = []
    for a in (5,7,9,11):
        for b in (5,7,9,11):
            if a>b or (a==5)!=(part=='five'):
                continue
            for p,bits in enumerate(eligible):
                for (flags,e),prices in groups.items():
                    l,r,L,R = flags
                    for pa,pb,fee,covered in prices:
                        if fee+cost(a-r-L,b-R-l,2*e-2-sum(flags),p//2^pa,p%2^pb)<=1:
                            bits &= ~covered
                while bits:
                    pick = bits & -bits
                    raw.append((a,b,p,SHAPES[pick.bit_length()-1]))
                    bits -= pick
    signatures = {(min(a,7),min(b,7),p,s) for a,b,p,s in raw}
    if part=='long':
        assert len(raw)==188 and len(signatures)==112
    else:
        assert len(raw)==130
        assert Counter((a,b) for a,b,p,s in signatures)=={(5,5):40,(5,7):76}
    return sorted(signatures)


@cache
def choices(n,sign,obs):
    # A five-bin gap is completely visible. In a longer gap the two orders
    # at each end suffice and at least four centered bins remain.
    offsets = ((0,1),(1,0),(1,2),(2,1))
    if n==5:
        offsets += ((0,3),(3,0),(2,3))
    opts = []
    for i,j in offsets:
        keep = obs[:i]+(obs[-j:] if j else ())
        length,p = n-i-j,sign^parity(keep)
        if not length and p:
            continue
        if length==2:
            tile = short(obs[i:5-j],1)
            fee = len(tile[2])+len(tile[3])-3
        else:
            fee = p
        opts.append((i,length,keep,fee))
    return opts


def plan(a,b,p,s,A,B,grid):
    for i,l,g,pa in choices(a,p//2,A):
        for j,r,h,pb in choices(b,p%2,B):
            other = len(g)+1
            u = (s[1],)+g+(s[4],)+h
            k = len(u)
            ca,cb = 3*(i+1),3*((other+1+j)%k)
            cuts = tuple(sorted(([ca] if l else [])+([cb] if r else [])))
            key = other,cuts,u
            if key in grid and len(grid[key])+pa+pb<=3*(k//2)**2+1:
                return key,((ca,i,l,pa),(cb,j,r,pb))
    return None


def realize(s,full_gaps,host,word,parts):
    j,u = host
    k = len(u)
    board,path = insert_physical_many(order(exchange(k,j),u),3*(k//2),word,
                                      [(cut,tile) for cut,(part,tile) in parts.items()])
    shapes,marked = [],[]
    for i,x in enumerate(u):
        if 3*i in parts:
            shapes.extend(parts[3*i][0])
        if i in (0,j):
            marked.append(len(shapes))
        shapes.append(x)
    x,y = marked
    assert tuple(shapes[x:]+shapes[:x])==(s[1],)+full_gaps[0]+(s[4],)+full_gaps[1]
    m = len(shapes)
    coarse = list(range(m))
    coarse[x],coarse[y] = coarse[y],coarse[x]
    assert board==[(v+3*(m//2))%(3*m) for v in order(coarse,shapes)]
    assert len(path)<=3*(m//2)**2+1
    replay(board,path)
    return len(path)


def expand(n,obs,p,rng):
    if n==5:
        assert parity(obs)==p
        return obs
    middle = tuple(rng.randrange(6) for _ in range(n-4))
    if parity(obs+middle)!=p:
        middle = ((1 if not parity(middle[:1]) else 0),)+middle[1:]
    return obs[:2]+middle+obs[2:]


def grid_replay(a,b,p,s,A,B,grid,rng):
    a = a if a==5 else 7+2*rng.randrange(8)
    b = b if b==5 else 7+2*rng.randrange(8)
    full_gaps = expand(a,A,p//2,rng),expand(b,B,p%2,rng)
    key,slots = plan(a,b,p,s,A,B,grid)
    j,_,u = key
    parts = {}
    for (cut,start,length,fee),gap in zip(slots,full_gaps):
        if length:
            part = gap[start:start+length]
            tile = short(part,1) if length==2 else sharp_even(part)
            assert len(tile[2])+len(tile[3])<=3*(length//2)**2+fee
            parts[cut] = part,tile
    return realize(s,full_gaps,(j,u),grid[key],parts)


def neutral(part,e):
    assert not parity(part)
    k = len(part)
    if k<=3:
        if k==1:
            assert part==(0,)
            tile = labels(part),3*e,(),()
        else:
            tile = small(part,e)
    elif k%2==0:
        tile = sharp_even(part)
    else:
        single = labels((0,)),3*(e-k//2),(),()
        if part[0]==0:
            tile = concatenate((single,sharp_even(part[1:])))
        else:
            assert part[-1]==0
            tile = concatenate((sharp_even(part[:-1]),single))
    assert len(tile[2])+len(tile[3])==3*e*(k-e)
    return tile


def odd_pair(gap):
    assert len(gap)>=7 and len(gap)%2 and gap[0]==gap[-1]==0 and parity(gap)
    i = next(i for i in range(0,len(gap)-1,2) if parity(gap[i:i+2]))
    tail = gap[i+2:]
    if len(tail)==3 and parity(tail[:1]):
        # The first two members of this tail are both odd and its last is ordered.
        i = len(gap)-2
    a,p,b = gap[:i],gap[i:i+2],gap[i+2:]
    assert not parity(a) and parity(p) and not parity(b)
    return a,p,b


def pair_library():
    rows = {}
    with gzip.open(PAIR_DATA,'rt') as file:
        for line in file:
            tag,*tokens = line.split()
            if tag!='pair':
                continue
            u,w = tuple(map(int,tokens[0])),tuple(map(int,tokens[1:]))
            for v,path in images(u,w):
                check_word(order(COARSE,v),3,CUTS,path)
                assert len(path)<=27
                rows[v] = path
    assert len(rows)==1296
    return rows


def pair_replay(s,A,B,pairs):
    a,p,b = odd_pair(A)
    x,q,y = odd_pair(B)
    parts = {}
    for cut,part,upper in ((3,a,0),(9,b,0),(12,x,1),(0,y,1)):
        if part:
            e = (len(part)+upper)//2
            parts[cut] = part,neutral(part,e)
    u = (s[1],)+p+(s[4],)+q
    return realize(s,(A,B),(3,u),pairs[u],parts)


@cache
def observations(n,x,y,sign):
    if n==5:
        return tuple((x,)+v+(y,) for v in product(range(6),repeat=3) if parity((x,)+v+(y,))==sign)
    return tuple((x,)+v+(y,) for v in product(range(6),repeat=2))


def verify():
    base,_ = preceding_words(raw_short=True)
    rng = Random(781)
    pairs = pair_library()
    neutral_tests = 0
    for body in product(range(6),repeat=5):
        g = (0,)+body+(0,)
        if parity(g):
            a,q,b = odd_pair(g)
            for part in (a,b):
                if part:
                    for e in {len(part)//2,(len(part)+1)//2}:
                        neutral(part,e)
            neutral_tests += 1
    assert neutral_tests==3888
    for part in LIBRARIES:
        groups,grid = read_library(part,base)
        counts = Counter()
        for a,b,p,s in short_contexts(part,groups):
            if a>=7 and p==3 and s in UNUSUAL:
                for _ in range(12):
                    left = expand(7+2*rng.randrange(8),(0,rng.randrange(6),rng.randrange(6),0),1,rng)
                    right = expand(7+2*rng.randrange(8),(0,rng.randrange(6),rng.randrange(6),0),1,rng)
                    counts['pair turns'] += pair_replay(s,left,right,pairs)
                    counts['pair replays'] += 1
                continue
            for A in observations(a,s[2],s[3],p//2):
                for B in observations(b,s[5],s[0],p%2):
                    assert plan(a,b,p,s,A,B,grid) is not None,(a,b,p,s,A,B)
                    counts['grids'] += 1
                    if counts['grids']%2683==1:
                        counts['grid turns'] += grid_replay(a,b,p,s,A,B,grid,rng)
                        counts['grid replays'] += 1
        if part=='long':
            assert counts['grids']==139968 and counts['pair replays']==48
        else:
            assert counts['grids']==466560+295488
        print(part,dict(counts),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
