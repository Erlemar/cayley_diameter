"""Check exact circular adjacent lengths and the sharp physical cap for three runs."""

from itertools import permutations
from math import comb
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


def board(x, y, z, r):
    n = x+y+z
    return [(v+r) % n for v in (*range(y,y+x), *range(y), *range(x+y,n))]


def charts(x, y, z, r):
    n = x+y+z
    return ((x,y,z,r,0), (y,z,x,(r+y) % n,x), (z,x,y,(r-x) % n,x+y))


def exact_adjacent(x, y, z, r):
    n = x+y+z
    return max(b*(n-b)-u*v for u,v,w,b,seam in charts(x,y,z,r))


def two_rectangles(x, y, z, b, other):
    c, d = b-x, x+z-b
    if min(c,d) < 0:
        raise ValueError('This width cannot allocate the fixed run.')
    if other:
        return (x,y+d,c), (y,x,d)
    return (x,y,c), (y,x+c,d)


def word(n, b, seam, exchanges):
    (s,u,v),(s2,u2,v2) = exchanges
    front = rectangle(u,v,s) if u and v else []
    back = rectangle(u2,v2,s2) if u2 and v2 else []
    return list(shifted(front,seam,n)) + list(shifted(undo(back),seam+b,n))


def check_shape(x,y,z,r,physical=False):
    n = x+y+z
    p = board(x,y,z,r)
    length = exact_adjacent(x,y,z,r)
    assert sum(outgoing_counts(minimum_lift(p))) == length
    candidates = [(u,v,w,b,seam) for u,v,w,b,seam in charts(x,y,z,r)
                  if u <= b <= u+w and b*(n-b)-u*v == length]
    assert candidates
    u,v,w,b,seam = candidates[0]
    for other in (False,True):
        moves = two_rectangles(u,v,w,b,other)
        assert sum(a*c for _,a,c in moves) == length
    if not physical:
        return 0
    # Keep the longer moved block as the unbroken side of its rectangle.
    path = word(n,b,seam,two_rectangles(u,v,w,b,v == 1))
    if u+v > 12:
        assert len(path) <= (n*n//4+4)//3
    for move in path:
        turn(p,abs(move)-1,4,1 if move>0 else -1)
    assert p == list(range(n))
    return len(path)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for n in range(4,9):
        count = 0
        for p in permutations(range(n)):
            runs = sum(p[(i+1)%n] != (p[i]+1)%n for i in range(n))
            assert runs != 1 and runs != 2
            count += runs == 3
        assert count == n*comb(n,3)
    shapes = 0
    for n in range(9,31):
        for x in range(1,n-1):
            for y in range(1,n-x):
                for r in range(n):
                    check_shape(x,y,n-x-y,r)
                    shapes += 1
    print('All three-offset formulas matched circular adjacent distance on',shapes,'labeled layouts.', flush=True)
    rng = Random(435617)
    turns = 0
    for _ in range(800):
        n = rng.randint(12,181)
        first,second = sorted(rng.sample(range(1,n),2))
        turns += check_shape(first,second-first,n-second,rng.randrange(n),True)
    print('Replayed 800 two-rectangle words,',turns,'physical four-turns.', flush=True)
