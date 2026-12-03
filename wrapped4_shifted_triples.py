"""Construct a word within the proposed diameter for every site shift of S_3^m."""

from functools import cache
from pathlib import Path
import gzip

from wrapped4_bin_offsets import rooted, short, sorting_word as aligned_word
from wrapped4_general import shifted, undo
from wrapped4_intervals import concatenate, physical_word
from wrapped4_triple_tiles import (
    INVERSES, MIRRORS, ODD, centers, choose_offsets, even_piece, few_odd,
    labels, mirror, parity, small, split_sizes,
)


def shift_records():
    with gzip.open(Path(__file__).with_name("triple_shift_words.txt.gz"), "rt") as data:
        for row in data:
            t,b,split,*word = row.split()
            k = int(split)
            moves = tuple(map(int,word))
            assert 0 <= k <= len(moves)
            yield tuple(map(int,t)), int(b), moves[:k], moves[k:]


@cache
def literals():
    rows = {}
    for t,b,a,c in shift_records():
        n = 3*len(t)
        for shape,off,p,q in ((t,b,a,c),(tuple(INVERSES[v] for v in t),n-b,
                                          tuple(undo(c)),tuple(undo(a)))):
            rows[shape,off] = p,q
            s = tuple(MIRRORS[v] for v in reversed(shape))
            rows[s,n-off] = mirror(p,n),mirror(q,n)
    return rows


def cap(n):
    return (n*n//4+4)//3


def finite_limit(k,b,p):
    n = 3*k
    b = min(b,n-b)
    if k == 5 and b in (1,2,4,5):
        return cap(n)
    if k == 4:
        waste = {1:(22,19), 2:(10,13), 4:(4,7), 5:(4,1)}[b][p]
    elif k == 6 and b == 7:
        waste = 4+3*p
    else:
        assert (k,b) in ((5,7),(6,8),(7,10))
        waste = 4-3*p
    return (b*(n-b)+waste)//3


def finite(shape,b):
    """A bounded fractional-offset tile, obtained literally or by one legal join."""
    k = len(shape)
    limit = finite_limit(k,b,parity(shape))
    table = literals()
    words = table.get((shape,b))
    if words is not None and sum(map(len,words)) <= limit:
        return labels(shape),b,*words
    for j in range(1,k):
        for e in centers(j):
            off = b-3*e
            for d in (0,k-j):
                inn = shape[d:d+j]
                out = shape[:d]+shape[d+j:]
                words = table.get((out,off))
                if words is None:
                    continue
                cross = (3*(k-j)-off)*e+off*(j-e)
                if sum(map(len,words))+3*e*(j-e)+parity(inn)+cross > limit:
                    continue
                inner = small(inn,e)
                if inner is None:
                    continue
                outer = labels(out),off,*words
                return concatenate([inner,outer] if d == 0 else [outer,inner])
    raise AssertionError(("Missing finite shift certificate",shape,b))


def joined_near(parts,index,b,build):
    """Give the site offset of the distinguished piece its required residue."""
    local = parts[index]
    others = parts[:index]+parts[index+1:]
    low = sum(len(t)//2 for t in others)
    high = sum((len(t)+1)//2 for t in others)
    n = 3*sum(map(len,parts))
    for sites in sorted(range(1,3*len(local)),key=lambda s:abs(3*len(local)-2*s)):
        if (b-sites)%3 or not low <= (b-sites)//3 <= high:
            continue
        if min(sites,3*len(local)-sites) not in {
            4:(4,5), 5:(7,), 6:(7,8), 7:(10,)
        }[len(local)]:
            continue
        offsets = iter(choose_offsets(others,(b-sites)//3))
        tiles = [finite(t,sites) if i == index else build(t,next(offsets))
                 for i,t in enumerate(parts)]
        waste = sum(3*(len(a)+len(c))-e*(len(s)-e) for s,e,a,c in tiles)
        if b*(n-b)+waste <= 3*cap(n):
            return concatenate(tiles)
    raise AssertionError(("Offsets could not be allocated",tuple(map(len,parts)),b))


def close_to_center(shape,b):
    m = len(shape)
    n = 3*m
    p = parity(shape)
    cycle = shape+shape[:3]
    anchor = next((i for i in range(m) if parity(cycle[i:i+4]) == p),None)
    if anchor is not None:
        start = (anchor+4)%m
        ordered = shape[start:]+shape[:start]
        pending = ordered[:-4]
        parts = []
        while len(pending) >= 4:
            j = next(j for j in range(4,len(pending)+1) if not parity(pending[:j]))
            parts.append(pending[:j])
            pending = pending[j:]
        parts.append(pending+ordered[-4:])
        return start,joined_near(parts,len(parts)-1,b,even_piece)

    if p:
        if m%2:
            sizes = [5]+([6] if (m-5)%4 else [])
            sizes += [4]*((m-sum(sizes))//4)
            return 0,joined_near(split_sizes(shape,sizes),0,b,small)
        start = next(i for i,v in enumerate(shape) if v in ODD)
        ordered = shape[start:]+shape[:start]
        parts = split_sizes(ordered,[5,5]+[4]*((m-10)//4))
        return start,joined_near(parts,0,b,small)

    if n-2*b == 2:
        return 0,concatenate([finite(shape[:4],5),rooted(shape[4:],(m-4)//2)])
    assert n-2*b == 4 and m%8 == 0
    if sum(v in ODD for v in shape[:4]) == 1:
        start = next(i for i in range(m) if shape[i] not in ODD and shape[(i+1)%m] not in ODD)
        ordered = shape[start:]+shape[:start]
        parts = split_sizes(ordered,[2,6]+[8]*((m-8)//8))
        return start,joined_near(parts,1,b,few_odd)
    if m == 8:
        for start in range(m):
            ordered = shape[start:]+shape[:start]
            for j in (1,2,3):
                first = ordered[:j]
                if not parity(first) and any(small(first,e) is not None for e in centers(j)):
                    # The three-bin short table may allow just one orientation.
                    for e in centers(j):
                        part = small(first,e)
                        f = b-3*e
                        k = m-j
                        allowed = {5:(7,8),6:(7,8,10,11),7:(10,11)}[k]
                        if part is not None and f in allowed:
                            return start,concatenate([part,finite(ordered[j:],f)])
        # One periodic shape requires the exceptional 4+4 split.
        for start in range(8):
            ordered = shape[start:]+shape[:start]
            first = finite(ordered[:4],4)
            last = small(ordered[4:],2)
            if len(first[2])+len(first[3]) == 11:
                return start,concatenate([first,last])
        raise AssertionError("The shifted eight-bin periodic gate failed.")
    start = next(i for i,v in enumerate(shape) if v not in ODD)
    ordered = shape[start:]+shape[:start]
    sizes = [6,5,6,7] if (m//8)%2 else []
    sizes += [6,5,5]*((m-sum(sizes))//16)
    parts = split_sizes(ordered,sizes)
    return start,joined_near(parts,sizes.index(5),b,small)


def far_from_center(shape,b):
    m = len(shape)
    zero = []
    d = 3*m-2*b
    while m >= 6 and d > (7 if m%2 else 10):
        zero.append(short(shape[:2],0))
        shape,m,d = shape[2:],m-2,d-6
    if m <= 5:
        last = finite(shape,b)
    else:
        local = {5:5, 7:4, 8:2, 10:1}[d]
        last = concatenate([finite(shape[:4],local), rooted(shape[4:],(b-local)//3)])
    return concatenate([*zero,last])


def sorting_word(shape,b):
    """Sort the site rotation by b of the bin-wise permutation encoded by shape."""
    shape = tuple(shape)
    m = len(shape)
    n = 3*m
    if m < 4 or any(v not in range(6) for v in shape) or not 0 <= b < n:
        raise ValueError("Use at least four bins and an offset in sites from zero through 3m-1.")
    if b%3 == 0:
        return aligned_word(shape,b//3)
    if 2*b > n:
        t = tuple(MIRRORS[v] for v in reversed(shape))
        return [-(1 if v > 0 else -1)*((n-abs(v)-3)%n+1) for v in sorting_word(t,n-b)]
    d = n-2*b
    start = 0
    if m <= 5 or (m <= 7 and d <= 4):
        tile = finite(shape,b)
    elif d <= 4:
        start,tile = close_to_center(shape,b)
    else:
        tile = far_from_center(shape,b)
    assert tile[1] == b
    word = list(shifted(physical_word(tile),3*start,n))
    assert len(word) <= cap(n)
    return word
