"""Check split fixed intervals using the ordinary adjacent chart and replay words.

With --tables, use the existing twelve-site distance arrays to extract the
local two-part words. Every fine move, including the middle route, is replayed.
"""
from itertools import accumulate
from pathlib import Path
from random import Random
import argparse
import mmap

from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords, arc_data
from wrapped4_blocks import exchange
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_permuted_blocks import adjacent_word


def skeleton(perm, widths, offsets):
    starts = list(accumulate(widths,initial=0))
    data = []
    for i,dest in enumerate(perm):
        h,e = widths[i],offsets[i]
        assert h == widths[dest] and h%3 == e%3 == 0
        assert not e or i == dest
        data.extend(starts[dest]//3+(j-e//3)%(h//3) for j in range(h//3))
    return data


def chart(perm,widths,offsets):
    pos,_,levels,cross = arc_data(perm,widths)
    b = sum(widths[i] for i in pos)+sum(offsets)
    n = sum(widths)
    q2 = (sum(w*w for i,w in enumerate(widths) if i!=perm[i])
          +sum(widths[i]**2 for i in levels)
          +2*sum(widths[i]*widths[j] for i,j in cross))
    q2 += 2*sum(e*(h-e) for h,e in zip(widths,offsets))
    relative = skeleton(perm,widths,offsets)
    y = [(v+b//3)%len(relative) for v in relative]
    adjacent = sum(outgoing_counts(minimum_lift(y)))
    assert 18*adjacent == 2*b*(n-b)-q2
    return b,y


class Intervals:
    def __init__(self,directory):
        self.index = TwelveSiteWords(directory)
        self.tables = {0:self.index.dist}
        for i in (3,6):
            with (Path(directory)/f'w4_packet_radius_{i}.bin').open('rb') as source:
                self.tables[i] = mmap.mmap(source.fileno(),0,access=mmap.ACCESS_READ)

    def value(self,order,offset):
        mask = sum(1<<i for i,x in enumerate(order) if x<6)
        low = self.index.ranks[tuple(x for x in order if x<6)]
        high = self.index.ranks[tuple(x-6 for x in order if x>=6)]
        return self.tables[offset][(self.index.masks[mask]*720+low)*720+high]

    def local_word(self,local,offset):
        if offset in (0,12):
            return self.index.word(local,0,12),[]
        inv = [local.index(i) for i in range(12)]
        if offset > 6:
            front,back = self.local_word(inv,12-offset)
            return undo(back),undo(front)
        current = inv
        front,back = [],[]
        d = self.value(current,offset)
        while d:
            found = False
            for j in range(9):
                for sign in (1,-1):
                    for left in (False,True):
                        child = current[:]
                        if left:
                            child = [j+(x-j+sign)%4 if j<=x<j+4 else x for x in child]
                        else:
                            turn(child,sign*(j+1))
                        if self.value(child,offset) != d-1:
                            continue
                        (front if left else back).append(-sign*(j+1))
                        current = child
                        found = True
                        break
                    if found:
                        break
                if found:
                    break
            assert found
            d -= 1
        assert current == [(i+offset)%12 for i in range(12)]
        return front,back[::-1]


def replay(perm,b,offsets,y,rng,tables):
    n = 12*len(perm)
    source,front,back = [],[],[]
    for i,j in enumerate(perm):
        local = list(range(12))
        rng.shuffle(local)
        a,c = tables.local_word(local,offsets[i])
        check = local[:]
        for move in a:
            turn(check,move)
        e = offsets[i]
        check = check[e:]+check[:e]
        for move in c:
            turn(check,move)
        assert check == list(range(12))
        source.extend((b+12*j+v)%n for v in local)
        front.extend(shifted(a,12*i,n))
        back.extend(shifted(c,b+12*j,n))
    middle = [letter for i in adjacent_word(y) for letter in exchange(3*i,3,3,n)]
    word = front+middle+back
    for move in word:
        turn(source,move,True)
    assert source == list(range(n))
    return len(word)


def verify(tables):
    rng = Random(20917)
    physical = turns = 0
    for sample in range(500):
        r = 2+sample%18
        perm = list(range(r))
        active = sorted(rng.sample(range(r),rng.randrange(r+1)))
        targets = active[:]
        rng.shuffle(targets)
        for i,j in zip(active,targets):
            perm[i] = j
        widths = [0]*r
        for i in range(r):
            if widths[i]:
                continue
            w = 12 if sample%4 == 0 else 3*rng.randint(1,7)
            j = i
            while not widths[j]:
                widths[j] = w
                j = perm[j]
        offsets = [3*rng.randint(0,w//3) if i==perm[i] else 0 for i,w in enumerate(widths)]
        b,y = chart(perm,widths,offsets)
        if tables and sample%20 == 0:
            turns += replay(perm,b,offsets,y,rng,tables)
            physical += 1
    print('Verified 500 triple routing and weighted deficit identities')
    if tables:
        print('Replayed',physical,'physical words with',turns,'turns')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables',help='directory with the local tables at 0, 3, 6')
    args = parser.parse_args()
    verify(Intervals(args.tables) if args.tables else None)
