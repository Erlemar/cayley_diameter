"""Replay centered 12-site matching words and check every prescribed cut.

Each gzip row gives the matching (one hex digit per site), the front length,
then the signed linear four-turns of the front and back. No search tables
are required. A cut may use any word in the row group for its matching.
"""
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
import gzip

from verify_triple_tiles import shadow, turn
from wrapped4_intervals import check, common_cut, concatenate, insert_many


def matchings(sites):
    if not sites:
        yield ()
        return
    start = sites[0]
    for i, mate in enumerate(sites[1:], 1):
        for edges in matchings(sites[1:i]+sites[i+1:]):
            yield ((start, mate),)+edges


def all_names():
    for pairs in matchings(tuple(range(12))):
        order = [0]*12
        for i,j in pairs:
            order[i],order[j] = j,i
        yield ''.join(format(v,'x') for v in order)


@cache
def cut_steps(letter, direction):
    return tuple(shadow(12,d,direction,(letter,)) for d in range(13))


def reach(word, direction):
    cuts = tuple(range(13))
    for letter in word:
        step = cut_steps(letter,direction)
        cuts = tuple(step[d] for d in cuts)
    return cuts


def cut_mask(front, back):
    reverse = tuple(-x for x in reversed(back))
    left, right = reach(front,-1), reach(front,1)
    rev_left,rev_right = reach(reverse,-1),reach(reverse,1)
    return sum(1<<d for d in range(13)
               if right[d] <= 6+rev_left[d] and left[d] >= rev_right[d]-6)


def checked_tile(name, front, back):
    sigma = tuple(int(ch,16) for ch in name)
    state = list(sigma)
    assert len(front)+len(back) <= 12
    for letter in front:
        turn(state,letter)
    state = state[6:]+state[:6]
    for letter in back:
        turn(state,letter)
    assert state == list(range(12))
    return sigma,6,front,back


def verify():
    all_cuts = (1<<13)-1
    individual = defaultdict(int)
    simultaneous = set()
    grouped = Counter()
    examples = []
    path = Path(__file__).with_name('twelve_matching_cuts.txt.gz')
    with gzip.open(path,'rt') as source:
        for line in source:
            name,split,*moves = line.split()
            split = int(split)
            moves = tuple(map(int,moves))
            front,back = moves[:split],moves[split:]
            tile = checked_tile(name,front,back)
            mask = cut_mask(front,back)
            individual[name] |= mask
            grouped[name] += 1
            if mask == all_cuts:
                simultaneous.add(name)
                if len(examples)<12:
                    assert all(common_cut(tile,d) for d in range(13))
                    examples.append(tile)
    assert set(individual) == set(all_names())
    assert all(v == all_cuts for v in individual.values())
    assert len(individual) == 10395
    # Compose at three different cuts, then make that entire tree a child
    # of a node with two consecutive siblings sharing a different gap.
    accumulated = insert_many(examples[0],list(zip((1,6,11),examples[1:4])))
    siblings = concatenate(examples[4:6])
    tree = insert_many(examples[6],[(3,accumulated),(8,siblings)])
    check(tree)
    n = len(tree[0])
    assert n == 84 and len(tree[2])+len(tree[3]) <= n*n//12
    print(len(individual),'matchings at each of 13 cuts;',len(simultaneous),
          'matchings guard every cut with a single word')
    print(sum(grouped.values()),'words; group sizes',dict(sorted(Counter(grouped.values()).items())))
    print('Replayed a nested word on',n,'sites in',len(tree[2])+len(tree[3]),'moves')


if __name__ == '__main__':
    verify()
