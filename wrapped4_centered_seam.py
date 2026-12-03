"""Sharp two-part words for a prescribed cut on an even number of twisted triples."""
from functools import cache
import gzip
from pathlib import Path

from verify_twelve_bin_interfaces import inverse
from wrapped4_bin_offsets import rooted
from wrapped4_general import undo
from wrapped4_intervals import check, common_cut, concatenate, insert
from wrapped4_triple_tiles import labels, mirror, parity, small


ROOT = Path(__file__).parent


# These are the seven indices of four-triple orders used by the literal
# 24-site archive. Every stored word is independently replayed on its labels.
LITERAL_ORDERS = {392:(1,2,0,1),462:(1,5,0,5),598:(2,0,1,2),599:(2,0,1,5),
                  1102:(5,0,5,2),1103:(5,0,5,5),1122:(5,2,0,1)}


@cache
def literal_pairs():
    pairs = {}
    with gzip.open(ROOT/'twelve_bin_pair_words.txt.gz','rt') as file:
        for line in file:
            a,b,split,*letters = map(int,line.split())
            if a not in LITERAL_ORDERS or b not in LITERAL_ORDERS:
                continue
            u,v = labels(LITERAL_ORDERS[a]),labels(LITERAL_ORDERS[b])
            s = u+tuple(12+x for x in v)
            for p,f,r in ((s,letters[:split],letters[split:]),
                          (inverse(s),undo(letters[split:]),undo(letters[:split]))):
                for q,front,back in ((p,f,r),(tuple(23-x for x in reversed(p)),mirror(f,24),mirror(r,24))):
                    pairs[q[:12],tuple(x-12 for x in q[12:])] = q,12,front,back
    assert len(pairs) == 14
    for tile in pairs.values():
        check(tile)
        assert len(tile[2])+len(tile[3]) == 48 and common_cut(tile,12)
    return pairs


@cache
def shell_words():
    shells = {}
    with gzip.open(ROOT/'twelve_bin_pair_shells.txt.gz','rt') as file:
        for line in file:
            name,e,split,*letters = line.split()
            p = tuple(ord(c)-65 for c in name)
            e,split,n = int(e),int(split),len(p)
            if e > 12:
                continue
            w = tuple(map(int,letters))
            tile = p,e,w[:split],w[split:]
            cost = len(w)-e*(n-e)//3
            for d in range(max(0,n-12),min(n,12)+1):
                if sorted(p[:d]) != list(range(d)) or not common_cut(tile,d):
                    continue
                key = p[:d],tuple(x-d for x in p[d:])
                table = shells.setdefault(key,{})
                if e not in table or cost < table[e][0]:
                    table[e] = cost,tile
    return shells


@cache
def pair_plan(u,v):
    tile = literal_pairs().get((u,v))
    if tile is not None:
        return ((12,12,tile),)
    shells = shell_words()
    U = [i for i in range(13) if sorted(u[:i]) == list(range(i))]
    V = [i for i in range(13) if sorted(v[:i]) == list(range(i))]

    @cache
    def solve(a,b,e):
        if a == 12 and b == 0:
            return (0,()) if e == 0 else (1000,())
        best = (1000,())
        for end in U:
            if end < a:
                continue
            for start in V:
                if start > b or (end == a and start == b):
                    continue
                left,right = tuple(x-a for x in u[a:end]),tuple(x-start for x in v[start:b])
                for amount,(cost,tile) in shells.get((left,right),{}).items():
                    if amount > e:
                        continue
                    rest,inside = solve(end,start,e-amount)
                    if cost+rest < best[0]:
                        best = cost+rest,((len(left),len(right),tile),)+inside
        return best

    cost,plan = solve(0,12,12)
    assert cost <= 0
    return plan


def surround(left, middle, right):
    child = middle
    for a,b,tile in reversed(pair_plan(labels(left),labels(right))):
        if child is None:
            child = tile
        elif not a:
            child = concatenate((child,tile))
        elif not b:
            child = concatenate((tile,child))
        else:
            child = insert(tile,a,child)
    return child


def sharp_even(shape):
    shape = tuple(shape)
    k = len(shape)
    assert k >= 4 and k%2 == 0
    tile = rooted(shape,k//2)
    target = 3*(k//2)**2+parity(shape)
    if len(tile[2])+len(tile[3]) <= target:
        return tile
    assert k >= 8 and not parity(shape)
    if k == 10 and not parity(shape[:5]):
        tile = concatenate((small(shape[:5],2),small(shape[5:],3)))
    elif not parity(shape[:4]):
        tile = concatenate((small(shape[:4],2),sharp_even(shape[4:])))
    elif not parity(shape[-4:]):
        tile = concatenate((sharp_even(shape[:-4]),small(shape[-4:],2)))
    else:
        gap = shape[4:-4]
        if len(gap) == 2:
            assert not parity(gap[:1]) and not parity(gap[1:])
            inner = small(gap,1)
            assert inner is not None
        else:
            inner = sharp_even(gap) if gap else None
        tile = surround(shape[:4],inner,shape[-4:])
    assert tuple(tile[0]) == labels(shape) and tile[1] == 3*k//2
    assert len(tile[2])+len(tile[3]) == target
    check(tile)
    return tile
