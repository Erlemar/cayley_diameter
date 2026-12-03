"""Verify the 21-site four-turn cap with two arbitrary misplaced pairs in an aligned cut."""
from functools import lru_cache
from itertools import combinations, product
import sys

from verify_binary_adjacent_maxima import rotate
from verify_scattered_single import compose, inverse, linear_radius, reflected, signed_max, tail_orders
from verify_shifted_endpoints import ordered_pair_paths
from verify_triple_tiles import turn


def advance(frontier, seen):
    new = set()
    for mask in frontier:
        for i in range(21):
            x = rotate(mask,i,21)
            v = x & 15
            for y in ((v>>1)|((v&1)<<3), ((v<<1)&15)|(v>>3)):
                if y != v:
                    new.add(rotate(x^v^y,21-i,21))
    return new-seen


def uncovered(w):
    arc = (1<<w)-1
    frontier = {arc^(1<<i)^(1<<j) for i in range(w) for j in range(w,21)}
    frontier.update(rotate(arc,i%21,21) for i in range(-3,4))
    seen = set(frontier)
    for _ in range(3):
        frontier = advance(frontier,seen)
        seen.update(frontier)
    masks = {arc^(1<<i)^(1<<j)^(1<<k)^(1<<l) for i,j in combinations(range(w),2)
             for k,l in combinations(range(w,21),2)}
    left = masks-seen
    assert left <= advance(frontier,seen)
    return sorted(left)


def parity(x):
    return sum(u>v for i,u in enumerate(x) for v in x[i+1:])%2


@lru_cache(None)
def pair_trips(w, points):
    distances = ordered_pair_paths(w)
    depth = distances[points][0]
    if not depth:
        return (tuple(range(w-2)),)
    rest = iter(range(w-2))
    board = [-1 if i==points[0] else -2 if i==points[1] else next(rest) for i in range(w)]
    out = {}
    for start in range(w-3):
        for sign in (1,-1):
            child = board.copy()
            turn(child,sign*(start+1))
            q = child.index(-1),child.index(-2)
            if distances[q][0] != depth-1:
                continue
            induced = tuple(x for x in child if x>=0)
            for final in pair_trips(w,q):
                out[compose(induced,final)] = True
                if len(out)==32:
                    return tuple(out)
    assert out
    return tuple(out)


@lru_cache(None)
def path(w,points,at_right):
    if at_right:
        points = tuple(w-1-i for i in points)
    maps = pair_trips(w,points)
    if at_right:
        maps = tuple(reflected(x) for x in maps)
    signs = {parity(x) for x in maps}
    assert len(signs)==1
    return ordered_pair_paths(w)[points][0], maps, signs.pop()


def verify(census,w):
    bad = uncovered(w)
    assert bad == {9:[25063,98767],10:[50127,82895,99279]}[w]
    b = 21-w
    tails = {}
    for k in (w-2,b-2):
        for d,orders in tail_orders(census,k,linear_radius(k)-1).items():
            tails[k,d%2] = orders

    @lru_cache(None)
    def necessary(width,src,dst,at_right,sign):
        _,sources,s = path(width,src,at_right)
        _,targets,t = path(width,dst,at_right)
        high = tails[width-2,sign^s^t]
        backwards = inverse(sources[0])
        possible = {compose(targets[0],compose(x,backwards)) for x in high}
        for first in sources:
            for last in targets:
                inv = inverse(last)
                possible = {u for u in possible if compose(inv,compose(u,first)) in high}
                if not possible:
                    return set()
        return possible

    def slots(mask):
        return (tuple(i for i in range(w) if not (mask>>i)&1),
                tuple(i-w for i in range(w,21) if (mask>>i)&1))

    initial = refined = 0
    for sm,tm,p,q,alpha,beta in product(bad,bad,range(2),range(2),range(2),range(2)):
        P,Q = slots(sm)
        T,U = slots(tm)
        U = U[::-1] if alpha else U
        T = T[::-1] if beta else T
        choices = []
        for seam,i,j in product((False,True),repeat=3):
            sa,tb = (P[::-1],U) if i else (P,U[::-1])
            sb,ta = (Q[::-1],T) if j else (Q,T[::-1])
            pay = 2
            for width,start,end,right,sign in ((w,sa,ta,not seam,p),(b,sb,tb,seam,q)):
                ds,_,ps = path(width,start,right)
                dt,_,pt = path(width,end,right)
                pay += ds+dt+signed_max(width-2,sign^ps^pt)
            choices.append((pay,sa,ta,not seam,sb,tb,seam))
        first = min(choice[0] for choice in choices)
        assert all(pay%2==first%2 for pay,*_ in choices)
        if first%2==0:
            continue  # Four binary moves plus the even terminal bound of 34.
        initial += 1
        if first<=37:
            continue
        refined += 1
        possible = [None,None]
        for pay,sa,ta,ra,sb,tb,rb in choices:
            if pay>39:
                continue
            for i,args in enumerate(((w,sa,ta,ra,p),(b,sb,tb,rb,q))):
                h = necessary(*args)
                possible[i] = h if possible[i] is None else possible[i]&h
            if any(h==set() for h in possible):
                break
        assert any(h==set() for h in possible)
    assert (initial,refined) == {9:(32,16),10:(72,22)}[w]
    return bad, initial, refined


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Pass the executable built from two_cut_census.cpp.')
    for w in (10,9):
        masks,initial,refined = verify(sys.argv[1],w)
        print(f'Width {w}: {len(masks)} residual masks, {initial} odd placement classes, '
              f'{refined} top-layer checks, all closed.',flush=True)
