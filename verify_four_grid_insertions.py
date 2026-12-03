"""Replay simultaneous decorated insertions on actual words from the four-site cover."""
from gzip import open as gzopen
from itertools import permutations
from random import Random

from verify_triple_tiles import turn
from wrapped4_general import shifted, undo
from wrapped4_growth import step
from wrapped4_intervals import check, insert_physical_many


def sample_records(path, rng):
    choices = []
    with gzopen(path, 'rb') as bank:
        number = 0
        while head := bank.read(3):
            n, e, length = head
            bins, turns = bank.read(n//4), bank.read(length)
            number += 1
            entry = n, e, bins, [m if m <= n else n-m for m in turns]
            if len(choices) < 900:
                choices.append(entry)
            else:
                j = rng.randrange(number)
                if j < len(choices):
                    choices[j] = entry
    return choices


def local_chart(h, rng):
    e = 3*rng.randrange(h//3+1)
    front, back = ([rng.choice((-1,1))*rng.randrange(1,h-2) for _ in range(rng.randrange(4,13))]
                   for _ in range(2))
    source = list(range(h))
    for m in undo(front+list(shifted(back,e,h))):
        turn(source,m,True)
    result = tuple((x-e)%h for x in source), e, front, back
    check(result)
    return result


def verify():
    rng = Random(241216)
    perms = list(permutations(range(4)))
    counts = [0,0,0]
    moves = 0
    for n,e,bins,word in sample_records('four_grid_words.gz',rng):
        guards = []
        for d in range(0,n,4):
            lo = hi = d
            for m in word:
                lo, hi = step(n,lo,-1,m), step(n,hi,1,m)
            if lo >= d+e-n and hi <= d+e:
                guards.append(d)
        eligible = [k for k in (1,2,3) if k <= len(guards) and counts[k-1] < 40]
        if not eligible:
            continue
        k = max(eligible)
        rel = [4*i+j for i,letter in enumerate(bins) for j in perms[letter]]
        intervals = [(d,local_chart(rng.choice((6,9,12)),rng)) for d in rng.sample(guards,k)]
        source, path = insert_physical_many(rel,e,word,intervals)
        for m in path:
            turn(source,m,True)
        assert source == list(range(len(source)))
        counts[k-1] += 1
        moves += len(path)
    assert counts == [40,40,40]
    print('Replayed',counts,'one-, two- and three-interval enlargements,',moves,'four-turns')


if __name__ == '__main__':
    verify()
