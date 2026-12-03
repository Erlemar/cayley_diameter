"""Sort arbitrary independent triple permutations at any whole-bin rotation."""

from functools import cache
from pathlib import Path
import gzip

from wrapped4_intervals import concatenate, physical_word
from wrapped4_general import shifted
from wrapped4_triple_tiles import (
    ODD, MIRRORS, centers, even_piece, join, labels, parity, small,
    sorting_word as centered_word, split_sizes,
)


@cache
def extra_words():
    words = {}
    with gzip.open(Path(__file__).with_name("triple_offset_words.txt.gz"), "rt") as data:
        for row in data:
            t, offset, split, *moves = row.split()
            shape = tuple(map(int,t))
            b, split = int(offset), int(split)
            moves = tuple(map(int,moves))
            words[shape,b] = (labels(shape), 3*b, moves[:split], moves[split:])
    return words


def short(shape, b):
    tile = extra_words().get((shape,b))
    if tile is not None:
        return tile
    assert b in centers(len(shape))
    tile = small(shape,b)
    assert tile is not None
    return tile


def rooted(shape, b):
    """At a prescribed seam, charge at most two minus the shape parity."""
    if len(shape) <= 3:
        return short(shape,b)
    parts = []
    pending = shape
    while len(pending) >= 8:
        length = next((j for j in range(4,len(pending)-3) if not parity(pending[:j])), None)
        if length is None:
            width = 4+len(pending)%2
            parts.append(pending[:width])
            parts.extend(pending[i:i+2] for i in range(width,len(pending)-4,2))
            pending = pending[-4:]
            break
        parts.append(pending[:length])
        pending = pending[length:]
    parts.append(pending)
    return join(parts,b,lambda t,u: small(t,u) if len(t) <= 7 else even_piece(t,u))


def unbalanced_four_or_six(shape):
    if len(shape) == 4:
        return short(shape,1)
    assert len(shape) == 6
    return concatenate([short(shape[:3],1), short(shape[3:],1)])


def imbalance_two(shape):
    m = len(shape)
    p = parity(shape)
    cycle = shape+shape[:3]
    anchor = next((i for i in range(m) if parity(cycle[i:i+4]) == p), None)
    if anchor is None:
        if not p:
            return 0, concatenate([short(shape[:4],1), rooted(shape[4:], (m-4)//2)])
        if m == 6:
            return 0, unbalanced_four_or_six(shape)
        sizes = [5,5]+[4]*((m-10)//4)
        parts = split_sizes(shape,sizes)
        return 0, concatenate([small(t,len(t)//2) for t in parts])

    start = (anchor+4)%m
    order = shape[start:]+shape[:start]
    parts = []
    pending = order[:-4]
    while len(pending) >= 4:
        length = next(j for j in range(4,len(pending)+1) if not parity(pending[:j]))
        parts.append(pending[:length])
        pending = pending[length:]
    parts.append(pending+order[-4:])
    if any(len(t)%2 for t in parts):
        return start, join(parts,m//2-1,even_piece)
    tail = unbalanced_four_or_six(parts[-1])
    return start, concatenate([*(even_piece(t,len(t)//2) for t in parts[:-1]),tail])


def sorting_word(shape, t):
    """A physical word within B_(3m) at any integer bin offset t, for m>=4."""
    shape = tuple(shape)
    m = len(shape)
    if m < 4 or any(v not in range(6) for v in shape) or not 0 <= t < m:
        raise ValueError("Use at least four bins and a valid bin rotation.")
    if 2*t > m:
        reflected = tuple(MIRRORS[v] for v in reversed(shape))
        word = sorting_word(reflected,m-t)
        n = 3*m
        return [-(1 if v > 0 else -1)*((n-abs(v)-3)%n+1) for v in word]
    h = m-2*t
    if h in (0,1):
        return centered_word(shape,t)
    start = 0
    if h == 2:
        start, tile = imbalance_two(shape)
    elif h == 3:
        if m == 5:
            tile = concatenate([short(shape[:2],0),short(shape[2:],1)])
        else:
            tile = concatenate([short(shape[:4],1),rooted(shape[4:],(m-5)//2)])
    elif h == 4:
        if m <= 6:
            pieces = [short(shape[:2],0),short(shape[2:4],0)] if m == 4 else [short(shape[:4],1),short(shape[4:],0)]
        else:
            size = m-8
            pieces = [short(shape[:4],1),short(shape[4:8],1)]
            if size:
                pieces.append(rooted(shape[8:], size//2))
        tile = concatenate(pieces)
    else:
        widths = ([3] if h%2 else [])+[2]*((h-(3 if h%2 else 0))//2)
        pieces = [short(part,0) for part in split_sizes(shape[:h],widths)]
        if t:
            pieces.append(rooted(shape[h:],t))
        tile = concatenate(pieces)
    assert tile[1] == 3*t
    word = list(shifted(physical_word(tile),3*start,3*m))
    assert len(word) <= ((3*m)**2//4+4)//3
    return word
