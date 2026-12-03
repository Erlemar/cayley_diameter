"""Verify the finite reduction and sorting words for all permutations with four circular runs."""

from itertools import permutations
from math import comb
from pathlib import Path
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


def rectangle_cost(u,v):
    area = u*v
    cost = area//3 + area%3
    if min(u,v) == 1:
        cost += 2*(area%3 != 0) + 2*(area == 1)
    return cost


def routes(x,y,z,c,d):
    # Each entry gives the initial position and the two block lengths.
    return (
        ((0,x,y),(x+y,z,c),(z,x+y+c,d)),
        ((0,x,y),(x+y,z+d,c),(z,x+y,d)),
    )


def price(route):
    return sum(rectangle_cost(u,v) for _,u,v in route)


def at_offset(x,y,z,w,r):
    ordered = (*range(y+z,y+z+x), *range(z,z+y), *range(z), *range(x+y+z,x+y+z+w))
    n = len(ordered)
    return [(a+r)%n for a in ordered]


def deficit(x,y,z):
    return x*z+y*abs(z-x)


def four_scores(x,y,z,w,r):
    n=x+y+z+w
    widths=[x,y,z,w]*2
    offsets = (r,r+y+z,r+z-x,r-x-y)
    return [v*(n-v)-deficit(*widths[i:i+3])
            for i,b in enumerate(offsets) for v in (b%n,)]


def reduced_exceptions():
    exceptions = set()
    checked = 0
    for x in range(1,7):
        for z in range(x,38):
            for y in range(1,38):
                q=deficit(x,y,z)
                if q >= 38 or x+y+z <= 12:
                    continue
                if z == x and (x <= 3 or y >= 4):
                    continue
                for c in range(59):
                    for d in range(59):
                        w=c+d
                        if not w or min(c,d)>4 or min(x,y,z,w)>=4:
                            continue
                        if x==z and (w<y or 2*x+min(y,w)<=12):
                            continue
                        b=x+y+c
                        n=b+z+d
                        if (2*b-n)**2//4+q >= 38:
                            continue
                        checked += 1
                        if min(map(price,routes(x,y,z,c,d))) > (n*n//4+4)//3:
                            exceptions.add((x,y,z,c,d))
    return checked,exceptions


def exceptional_words():
    words = {}
    for row in Path(__file__).with_name('four_run_exceptions.txt').read_text().splitlines():
        x,y,z,c,d,length,*moves=map(int,row.split())
        key=x,y,z,c,d
        p=at_offset(x,y,z,c+d,x+y+c)
        assert key not in words and len(moves)==length <= (len(p)**2//4+4)//3
        for move in moves:
            assert 1 <= abs(move) <= len(p)
            turn(p,abs(move)-1,4,1 if move>0 else -1)
        assert p == list(range(len(p)))
        words[key]=length
    return words


def literal_routes():
    rng=Random(403764)
    total=0
    for _ in range(400):
        x,y,z = (rng.randint(1,25) for _ in range(3))
        z=max(x,z)
        c,d=rng.randrange(25),rng.randrange(25)
        if not c+d: d=1
        p=at_offset(x,y,z,c+d,x+y+c)
        n=len(p)
        if n<12: continue
        for route in routes(x,y,z,c,d):
            a,b,e=(rectangle(u,v,s) if u and v else [] for s,u,v in route)
            moves=a+b+list(shifted(undo(e),x+y+c,n))
            assert len(moves)==price(route)
            copy=p[:]
            for t in moves: turn(copy,abs(t)-1,4,1 if t>0 else -1)
            assert copy==list(range(n))
            total+=len(moves)
    return total


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    for n in range(4,9):
        counts=[0]*(n+1)
        for p in permutations(range(n)):
            runs=sum(p[(i+1)%n]!=(p[i]+1)%n for i in range(n))
            counts[runs]+=1
        assert counts[4]==n*comb(n,4)
    full=0
    for n in range(9,19):
        for x in range(1,n-2):
            for y in range(1,n-x-1):
                for z in range(1,n-x-y):
                    w=n-x-y-z
                    for r in range(n):
                        p=at_offset(x,y,z,w,r)
                        assert max(four_scores(x,y,z,w,r))==sum(outgoing_counts(minimum_lift(p)))
                        full+=1
    checked, needed = reduced_exceptions()
    words = exceptional_words()
    assert needed == set(words) and len(words)==7
    print('Four-score controls',full,'reduced charts',checked,'exception words',len(words),
          'terminal turns',sum(words.values()),flush=True)
    print('Physical three-rectangle replay turns',literal_routes(),flush=True)
