"""Verify the weighted arc identity and the two gatherings for permuted intervals."""
from functools import cache
from itertools import accumulate, permutations
from math import factorial
from pathlib import Path
from random import Random
import argparse
import mmap

from wrapped4_general import shifted, undo
from wrapped4_runs import rectangle
from verify_triple_tiles import turn


def linear_diameter(s):
    assert s >= 6
    return (s*(s-1)//2+4)//3


def allowance(w, depth):
    r = 0 if w%3 == 0 else depth%3
    return 3*linear_diameter(w+r)-w*r


def saving(w):
    return 3*(w//3)-6


def potential(v):
    return -int(v%3 != 0)


def check_local():
    for w in range(6,96):
        for d in range(9):
            e = 2*allowance(w,d)-w*w+saving(w)
            assert e <= potential(d+w)-potential(d)
            assert e <= 1


def arc_data(perm, weights):
    inverse = tuple(perm.index(i) for i in range(len(perm)))
    positive = {i for i,x in enumerate(perm) if i<x}
    reverse = {i for i,x in enumerate(inverse) if i<x}
    crossings = [(i,j) for arcs in (perm,inverse)
                 for i,x in enumerate(arcs) for j in range(i+1,x) if x<arcs[j]]
    return positive,reverse,positive^reverse,crossings


def features(perm, weights, selected_fixed):
    positive,reverse,levels,crossings = arc_data(perm, weights)
    fixed = {i for i,x in enumerate(perm) if i==x}
    assert selected_fixed <= fixed
    front = sorted(positive|selected_fixed,key=perm.__getitem__)
    back = [x for i,x in enumerate(perm) if i not in positive|selected_fixed]
    base = total = 0
    groups = []
    for order in (front,back):
        remaining = list(range(len(perm)))
        band = []
        for i in order:
            d = sum(weights[j] for j in remaining[:remaining.index(i)])
            w = weights[i]
            base += w*d
            total += w*d+allowance(w,d)
            band.append((i,d))
            remaining.remove(i)
        groups.append(band)
    n = sum(weights)
    b = sum(weights[i] for i in front)
    area = b*(n-b)
    cross = sum(weights[i]*weights[j] for i,j in crossings)
    level = sum(weights[i]**2 for i in levels)
    moving = sum(w*w for i,w in enumerate(weights) if i not in fixed)
    assert 2*(area-base) == moving+level+2*cross
    margin = (sum(weights[i]**2 for i in fixed)-level-2*cross
              -sum(map(saving,weights))+2*(len(fixed)+len(levels)+len(crossings))
              +potential(b)+potential(n-b))
    assert 2*(total-area) <= margin
    if not fixed:
        assert total <= area
    return total,b,groups


class TwelveSiteWords:
    """Recover actual padded rotations from the project's offset-zero BFS table."""
    def __init__(self, directory):
        path = Path(directory)/'w4_packet_radius_0.bin'
        with path.open('rb') as f:
            self.dist = mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
        assert len(self.dist) == factorial(12)
        low = list(permutations(range(6)))
        self.ranks = {v:j for j,v in enumerate(low)}
        self.masks = {v:j for j,v in enumerate(i for i in range(4096) if i.bit_count()==6)}

    def distance(self,p):
        mask = sum(1<<i for i,x in enumerate(p) if x<6)
        lo = self.ranks[tuple(x for x in p if x<6)]
        hi = self.ranks[tuple(x-6 for x in p if x>=6)]
        return self.dist[(self.masks[mask]*720+lo)*720+hi]

    def word(self,order,at,n):
        assert len(order)<=12<=n
        start = min(at,n-12)
        offset = at-start
        state = list(range(12))
        state[offset:offset+len(order)] = [offset+x for x in order]
        d = self.distance(state)
        result = []
        while d:
            for letter in (v for j in range(1,10) for v in (j,-j)):
                child = state[:]
                turn(child,letter)
                if self.distance(child)<d:
                    break
            else:
                raise AssertionError('inconsistent linear distance')
            result.append((1 if letter>0 else -1)*(start+abs(letter)))
            state = child
            d -= 1
        return result


def replay_case(perm, weights, selected, rng, tables):
    total,b,groups = features(perm,weights,selected)
    starts = list(accumulate(weights,initial=0))
    n = starts[-1]
    sigma = []
    for i,dest in enumerate(perm):
        assert weights[i] == weights[dest]
        internal = list(range(starts[dest],starts[dest+1]))
        rng.shuffle(internal)
        sigma.extend(internal)
    chosen = {x for i,_ in groups[0] for x in range(starts[i],starts[i+1])}
    wants = (sorted(sigma[x] for x in chosen),[y for i,y in enumerate(sigma) if i not in chosen])
    words = []
    for source,desired,band in zip((sigma,list(range(n))),wants,groups):
        state = source[:]
        placed = 0
        route = []
        for i,d in band:
            w = weights[i]
            r = 0 if w%3 == 0 else d%3
            want = desired[placed:placed+w]
            marks = state[placed+d:placed+d+w]
            assert set(marks) == set(want)
            small = list(range(w,w+r))+[want.index(v) for v in marks]
            part = tables.word(small,placed+d-r,n)
            part += rectangle(d-r,w,placed) if d>r else []
            for letter in part:
                turn(state,letter)
            route += part
            placed += w
            assert state[:placed] == desired[:placed]
        words.append(route)
    word = words[0]+list(shifted(undo(words[1]),b,n))
    assert 3*len(word) <= total
    state = [(v+b)%n for v in sigma]
    for letter in word:
        turn(state,letter,True)
    assert state == list(range(n))
    return len(word)


def check(tables=None):
    check_local()
    rng = Random(613708)
    orders = words = turns = 0
    for r in range(2,9):
        for perm in permutations(range(r)):
            weights = [0]*r
            for i in range(r):
                if not weights[i]:
                    weight = rng.randrange(6,11)
                    j = i
                    while not weights[j]:
                        weights[j] = weight
                        j = perm[j]
            selected = {i for i,v in enumerate(perm) if i==v and rng.randrange(2)}
            features(perm,weights,selected)
            orders += 1
            if tables and orders%491 == 0:
                turns += replay_case(perm,weights,selected,rng,tables)
                words += 1
    print('Verified the weighted bounds on',orders,'bin orders')
    if tables:
        print('Replayed',words,'fine-site words with',turns,'turns')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables',help='directory containing w4_packet_radius_0.bin')
    options = parser.parse_args()
    check(TwelveSiteWords(options.tables) if options.tables else None)
