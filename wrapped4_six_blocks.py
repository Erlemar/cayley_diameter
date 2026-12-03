"""Construct a centered physical sorting word for any sequence of six-site block ranks.

Example: python3 wrapped4_six_blocks.py 120 0 29 415 1
The output gives signed one-based starts for cyclic four-site rotations.
"""
from functools import cache
import gzip
import sys

from verify_six_block_bound import DATA, INVERSE, MIRROR, ODD, ORDERS, encode
from wrapped4_general import undo
from wrapped4_intervals import check, concatenate, insert, physical_word
from wrapped4_permuted_blocks import local_six


ODD_SET = frozenset(ODD)


def relative(blocks):
    return tuple(6*j+a for j,b in enumerate(blocks) for a in ORDERS[b])


def mirror_word(word, n):
    return tuple((1 if m < 0 else -1)*(n-2-abs(m)) for m in word)


def reflected(tile):
    sigma,b,front,back = tile
    n = len(sigma)
    return (tuple(n-1-x for x in reversed(sigma)), n-b,
            mirror_word(front,n), mirror_word(back,n))


def join(*parts):
    return concatenate(tile for tile in parts if tile is not None)


def fill(tile, cut, child):
    return tile if child is None else insert(tile,cut,child)


def charge(tile):
    return len(tile[2])+len(tile[3])-len(tile[0])**2//12


class Bank:
    def __init__(self):
        self.tables = {}
        with gzip.open(DATA, "rt", encoding="ascii") as f:
            for line in f:
                width, cut, *values = map(int,line.split())
                shape = values[:width]
                split,*word = values[width:]
                encoded = bytes([split]+[m+32 for m in word])
                key = encode(shape)
                for d in (cut, -1):
                    table = self.tables.setdefault((width,d), {})
                    old = table.get(key)
                    if old is None or len(encoded) < len(old):
                        table[key] = encoded

    @cache
    def literal(self, shape, cut=-1):
        n = 6*len(shape)
        if len(shape) == 1:
            return local_six()[ORDERS[shape[0]]] if cut == -1 else None
        best = None
        for mir in (False,True):
            s = tuple(MIRROR[x] for x in reversed(shape)) if mir else shape
            d = n-cut if mir and cut > 0 else cut
            table = self.tables.get((len(s),d), {})
            for inv in (False,True):
                key = encode(tuple(INVERSE[x] for x in s) if inv else s)
                value = table.get(key)
                if value is None or (best and len(value)-1 >= len(best[2])+len(best[3])):
                    continue
                i,*word = value
                f = tuple(m-32 for m in word[:i])
                b = tuple(m-32 for m in word[i:])
                if inv:
                    f,b = undo(b),undo(f)
                if mir:
                    f,b = mirror_word(f,n),mirror_word(b,n)
                best = relative(shape),n//2,f,b
        return best

    @cache
    def exterior(self, shape, left):
        """Return the cheapest recorded way to insert an interval at this cut."""
        if left == 1 and len(shape) == 3:
            rev = tuple(MIRROR[x] for x in reversed(shape))
            choice = self.exterior(rev,2)
            if choice is None:
                return None
            cost,make = choice
            return cost, lambda y: reflected(make(reflected(y) if y is not None else None))
        options = []
        tile = self.literal(shape,6*left)
        if tile is not None:
            options.append((charge(tile), lambda y: fill(tile,6*left,y)))
        if len(shape) == 3:
            a,b,c = shape
            ta,tb,tc = [self.literal((i,)) for i in shape]
            ab = self.literal((a,b))
            options.append((charge(ab)+charge(tc), lambda y: join(ab,y,tc)))
            options.append((charge(ta)+charge(tb)+charge(tc), lambda y: join(ta,tb,y,tc)))
            ac = self.literal((a,c),6)
            if ac is not None:
                options.append((charge(ac)+charge(tb), lambda y: fill(ac,6,join(tb,y))))
            bc = self.literal((b,c),6)
            if bc is not None:
                options.append((charge(ta)+charge(bc),lambda y: join(ta,fill(bc,6,y))))
            if shape == (120,0,1):
                tip = self.literal((120,1),9)
                unit = tuple(range(3))
                def stretch(y):
                    inner = join((unit,0,(),()),y,(unit,3,(),()))
                    return insert(tip,9,inner)
                options.append((charge(tip),stretch))
        return min(options,key=lambda x:x[0]) if options else None

    @cache
    def small(self, shape):
        """Evaluate all the shorter joins and protected exteriors on up to four blocks."""
        n = len(shape)
        tile = self.literal(shape)
        choices = [] if tile is None else [(charge(tile),lambda: tile)]
        for i in range(1,n):
            ca,fa = self.small(shape[:i])
            cb,fb = self.small(shape[i:])
            choices.append((ca+cb,lambda fa=fa,fb=fb: join(fa(),fb())))
        for l,r in ((1,1),(1,2),(2,1)):
            if l+r >= n:
                continue
            ext = self.exterior(shape[:l]+shape[-r:],l)
            if ext is not None:
                cost,make = ext
                child,build = self.small(shape[l:n-r])
                choices.append((cost+child,lambda make=make,build=build: make(build())))
        if n == 3:
            # A three-block exterior can also be used with an empty inserted interval.
            for l in (1,2):
                cost,make = self.exterior(shape,l)
                choices.append((cost,lambda make=make: make(None)))
        return min(choices,key=lambda x:x[0])

    def centered(self, blocks):
        blocks = tuple(blocks)
        if not blocks or any(b < 0 or b >= 720 for b in blocks):
            raise ValueError("Expected a nonempty list of zero-based S6 permutation ranks.")
        sign = sum(b in ODD_SET for b in blocks)%2
        # Save the exterior callbacks. The proof removes at most three blocks
        # at a time and never needs to backtrack on a qualifying choice.
        start,end = 0,len(blocks)
        wrap = []
        while end-start > 4:
            for l,r in ((1,0),(0,1),(2,0),(0,2),(1,1),(2,1),(1,2)):
                a = blocks[start:start+l]
                c = blocks[end-r:end] if r else ()
                if not (a and c):
                    cost,make = self.small(a+c)
                    exterior = ((lambda y,make=make: join(make(),y)) if a else
                                (lambda y,make=make: join(y,make())))
                else:
                    option = self.exterior(a+c,l)
                    if option is None:
                        continue
                    cost,exterior = option
                child_sign = sign ^ (sum(b in ODD_SET for b in a+c)%2)
                if cost+child_sign <= sign:
                    wrap.append(exterior)
                    start,end,sign = start+l,end-r,child_sign
                    break
            else:
                raise RuntimeError("No certified exterior found.")
        cost,make = self.small(blocks[start:end])
        if end-start >= 2 and cost > sign:
            raise RuntimeError("The terminal interval exceeds its budget.")
        tile = make()
        for add in reversed(wrap):
            tile = add(tile)
        assert tile[0] == relative(blocks) and tile[1] == 3*len(blocks)
        if len(blocks) >= 2:
            assert charge(tile) <= sum(b in ODD_SET for b in blocks)%2
        check(tile)
        return tile


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) < 2:
        raise SystemExit("Usage: python3 wrapped4_six_blocks.py BLOCK_RANK ...")
    result = Bank().centered(tuple(map(int,sys.argv[1:])))
    print(*physical_word(result))
