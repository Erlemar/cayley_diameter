"""Construct full words when two labels in each triple move to antipodal sites.

The remaining ranks can reverse in each half, or permute blocks of six and
nine ranks with the internal orders described in the research note.
"""
from collections import Counter
from functools import cache
from itertools import permutations
from random import Random

from verify_triple_tiles import turn
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import rectangle


def inversions(order):
    return sum(x > y for i,x in enumerate(order) for y in order[i+1:])


def local_order(visits, prefix):
    """Rank the selected positions first in visit order and all blanks stably."""
    length = prefix+3*len(visits)-2
    sites = [prefix+3*j for j in visits]
    indices = sites+[j for j in range(length) if j not in sites]
    ranks = [0]*length
    for rank,j in enumerate(indices):
        ranks[j] = rank
    return tuple(ranks)


@cache
def local_path(order, budget):
    """Search four-turns at a bounded excess, recording literal generators."""
    if order == tuple(range(len(order))):
        return ()
    options = []
    for j in range(len(order)-3):
        a,b,c,d = order[j:j+4]
        for sign,corrected,chunk in ((1,(a>b)+(a>c)+(a>d),(b,c,d,a)),
                                     (-1,(a>d)+(b>d)+(c>d),(d,a,b,c))):
            waste = 6-2*corrected
            if waste <= budget:
                options.append((waste,sign*(j+1),order[:j]+chunk+order[j+4:]))
    for waste,move,child in sorted(options):
        rest = local_path(child,budget-waste)
        if rest is not None:
            return (move,)+rest
    return None


def local_word(visits, prefix, budget):
    order = local_order(visits,prefix)
    word = local_path(order,budget)
    if word is not None:
        trial = list(order)
        for move in word:
            turn(trial,move)
        assert trial == list(range(len(order)))
        assert 3*len(word)-inversions(order) <= budget
    return word


# Entries give source visits. Reversing every rank gives the target visits.
MIRROR = {
    (5,1): (0,4,3,1,2),
    (6,0): (0,1,5,4,3,2),
    (7,0): (0,1,2,6,5,4,3), (7,2): (0,1,2,5,6,4,3),
    (8,1): (0,1,2,5,7,6,4,3),
    (9,0): (0,1,2,3,7,8,6,5,4),
    (10,0): (0,1,2,3,4,8,9,7,6,5), (10,2): (0,1,2,3,4,7,9,8,6,5),
}


@cache
def mirror_paths(size, prefix):
    source = MIRROR[size,prefix]
    target = tuple(size-1-i for i in source)
    plans = []
    for visits in (source,target):
        area = inversions(local_order(visits,prefix))
        word = local_word(visits,prefix,2*area%6)
        assert word is not None
        plans.append(word)
    excess = 3*sum(map(len,plans))-2*size*prefix-5*size*(size-1)//2
    assert excess == 2*int((size,prefix) in ((7,2),(10,2)))
    return tuple(plans)


@cache
def six_paths():
    """One pair of physically replayed local words for each relative order."""
    options = []
    for visits in permutations(range(6)):
        area = inversions(local_order(visits,0))
        word = local_word(visits,0,2*area%6)
        if word is not None:
            options.append((visits,word))
    best = {}
    for source,front in options:
        for target,back in options:
            relative = [0]*6
            for i,j in zip(source,target):
                relative[i] = j
            key = tuple(relative)
            if key not in best or len(front)+len(back) < sum(map(len,best[key])):
                best[key] = (front,back)
    assert len(options) == 568
    assert Counter(sum(map(len,pair)) for pair in best.values()) == {24:350,25:360,26:10}
    return best


def place(source, ranks, prefix, local, done):
    """Local packing, then pass the packed marks across the preceding entries."""
    k = len(source)//3
    indices = [i for i,v in enumerate(source) if v in ranks]
    size = len(indices)
    assert size and indices == [indices[0]+3*j for j in range(size)]
    start = indices[0]-prefix
    assert start >= done and (size%3 == 0 or (start-done)%3 == 0)
    word = list(shifted(local,start,3*k))+rectangle(start-done,size,done)
    for move in word:
        turn(source,move)
    assert set(source[done:done+size]) == ranks
    return word


def half_words(order, groups, residue, first_prefix=0):
    """Groups list target rank intervals in the common order of extraction."""
    k = len(order)
    identity = list(range(3*k))
    source = identity[:]
    for i,v in enumerate(order):
        source[3*i+residue] = 3*v+residue
    front,back = [],[]
    done = 0
    for start,size in groups:
        marks = {3*j+residue for j in range(start,start+size)}
        relative = tuple(j-start for j in order if start <= j < start+size)
        prefix = first_prefix if done == 0 else 0
        if relative == tuple(reversed(range(size))):
            left,right = mirror_paths(size,prefix)
        else:
            assert size == 6 and prefix == 0
            left,right = six_paths()[relative]
        front += place(source,marks,prefix,left,done)
        back += place(identity,marks,prefix,right,done)
        done += size
    assert done == k and source == identity
    return front,back


def physical(perms, residue):
    """Use a leftward reading in the first half and a rightward one in the second."""
    k = len(perms[0])
    n = 6*k
    result = [(i+3*k)%n for i in range(n)]
    for side,order in enumerate(perms):
        def site(i):
            return 3*i+residue if side == 0 else n-1-(3*i+2-residue)
        for i,v in enumerate(order):
            result[site(i)] = site(v)
    return result


def combined_word(perms, groups, residue, prefixes=(0,0)):
    k = len(perms[0])
    n = 6*k
    left,restore_left = half_words(perms[0],groups[0],residue,prefixes[0])
    right,restore_right = half_words(perms[1],groups[1],2-residue,prefixes[1])
    def reflect(word):
        return [(-1 if m>0 else 1)*(n-2-abs(m)) for m in word]
    return left+reflect(right)+rectangle(2*k,2*k,k)+undo(reflect(restore_right))+undo(restore_left)


def mirror_case(k):
    assert k >= 2
    order = tuple(reversed(range(k)))
    if k <= 4:
        source = physical((order,order),0)
        word = local_path(tuple(source),2*inversions(source)%6)
        assert word is not None
        return source,word
    first = (0,7,8,9,10,5)[k%6]
    residue = int(first in (5,8))
    groups = []
    if first:
        groups.append((k-first,first))
    groups.extend((j,6) for j in range(0,k-first,6))
    prefixes = (residue,2-residue) if first and first%3 else (0,0)
    return physical((order,order),residue),combined_word((order,order),(groups,groups),residue,prefixes)


def replay(source, word):
    state = source[:]
    for move in word:
        turn(state,move)
    assert state == list(range(len(state)))


def generated_half(sizes,rng,all_reversed):
    groups = []
    start = 0
    for size in sizes:
        groups.append((start,size))
        start += size
    source = groups[:]
    rng.shuffle(source)
    perm = []
    for a,s in source:
        row = list(range(a,a+s))
        if all_reversed or s == 9:
            row.reverse()
        else:
            rng.shuffle(row)
        perm.extend(row)
    return tuple(perm),groups


if __name__ == '__main__':
    six_paths()
    rng = Random(15327)
    mirror_turns = block_turns = 0
    for k in range(2,91):
        source,word = mirror_case(k)
        t = 9*k*k-k
        assert inversions(source) == t == sum(outgoing_counts(minimum_lift(source)))
        assert len(word) == t//3+t%3
        replay(source,word)
        mirror_turns += len(word)
    for j in range(100):
        s = [rng.choice((6,9)) for _ in range(rng.randrange(1,9))]
        t = s[:]
        rng.shuffle(t)
        if 3 <= t.count(6) and rng.randrange(2):
            for _ in range(3):
                t.remove(6)
            t.extend((9,9))
        elif t.count(9) >= 2 and rng.randrange(2):
            t.remove(9)
            t.remove(9)
            t.extend((6,6,6))
        k = sum(s)
        all_reversed = j%2 == 0
        p,left = generated_half(s,rng,all_reversed)
        q,right = generated_half(t,rng,all_reversed)
        residue = rng.randrange(3)
        source = physical((p,q),residue)
        word = combined_word((p,q),(left,right),residue)
        area = 8*k*k+inversions(p)+inversions(q)
        assert area == inversions(source) == sum(outgoing_counts(minimum_lift(source)))
        assert len(word) <= 3*k*k and (not all_reversed or 3*len(word) == area)
        replay(source,word)
        block_turns += len(word)
    print('Six-mark products at costs 24, 25, 26:',350,360,10)
    print('89 optimal reversals and 100 block examples:',mirror_turns,block_turns,'literal turns')
