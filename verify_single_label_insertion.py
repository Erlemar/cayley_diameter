"""Lift a wrapped four-turn word past one marked label and verify the worst sweep costs."""

import argparse
from functools import lru_cache
from itertools import product
from pathlib import Path
from random import Random
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_five_run_steps import replay
from verify_twentyone_adjacent_layers import build
from wrapped4_single_site import turn


def barrier(n, s, height):
    """Fewest old turns that can force at least s+2*height sweeps, for s >= 0."""
    if not height:
        return 0, ()
    width = height+s
    choices = {}

    @lru_cache(None)
    def remaining(rows):
        if rows[-1] == width:
            return 0
        events = [0]*n
        for j, filled in enumerate(rows):
            if filled == width or (j and rows[j-1] == filled):
                continue
            gap = 3*(filled-j)%n
            for offset in (1,2,3):
                events[(gap-offset)%n] |= 1 << j
        best = width*height+1
        for bits in set(events)-{0}:
            after = tuple(v+((bits>>j)&1) for j,v in enumerate(rows))
            cost = 1+remaining(after)
            if cost < best:
                best = cost
                choices[rows] = (events.index(bits), after)
        return best

    start = (0,)*height
    length = remaining(start)
    word = []
    while start in choices:
        event, start = choices[start]
        word.append(event+1)
    assert len(word) == length
    return length, tuple(word)


def embedded(site, cut, old_size):
    return site + (site-cut)//old_size + 1


def old_board(board, marker, s):
    n = len(board)
    old = n-1
    assert (marker+3*s)%n == board[marker]
    ranks = {(marker+embedded(j,3*s,old))%n:j for j in range(old)}
    assert len(ranks) == old and board[marker] not in ranks
    return [ranks[board[(marker+embedded(j,0,old))%n]] for j in range(old)]


def embed_board(p, marker, s):
    old, n = len(p), len(p)+1
    board = [None]*n
    board[marker] = (marker+3*s)%n
    for j,v in enumerate(p):
        board[(marker+embedded(j,0,old))%n] = (marker+embedded(v,3*s,old))%n
    assert sorted(board) == list(range(n)) and old_board(board,marker,s) == p
    return board


def lift(old_size, word, marker, s):
    """Find the shortest sweep schedule for this word and this integer winding."""
    n = old_size+1
    assert old_size >= 6
    reach = abs(s)+2*len(word)+3
    costs = {k:abs(k) for k in range(-reach,reach+1)}
    parents = []
    for move in word:
        start = abs(move)-1
        previous = {}
        updated = costs.copy()
        for k in costs:
            if (3*k-start)%old_size in (1,2,3):
                neighbor = min((v for v in (k-1,k+1) if v in costs),key=costs.get)
                updated[k] = 1+costs[neighbor]
                previous[k] = neighbor
        costs = updated
        parents.append(previous)
    k = s
    stages = []
    for move, previous in zip(reversed(word),reversed(parents)):
        old_k = previous.get(k,k)
        stages.append((move,old_k,k))
        k = old_k
    physical = []

    def travel(first, last):
        while first < last:
            physical.append(1+(marker+3*first)%n)
            first += 1
        while first > last:
            first -= 1
            physical.append(-(1+(marker+3*first)%n))

    travel(0,k)
    for move, first, last in reversed(stages):
        start = abs(move)-1
        assert (3*first-start)%old_size not in (1,2,3)
        physical.append((1 if move>0 else -1)*(1+(marker+embedded(start,3*first,old_size))%n))
        travel(first,last)
    assert len(physical) == len(word)+costs[s]
    return physical, costs[s]


def run_witness(n, word, marker, s):
    permutation = list(range(n))
    for move in reversed(word):
        turn(permutation,abs(move)-1,4,-1 if move>0 else 1)
    replay(permutation,word)
    full = embed_board(permutation,marker,s)
    physical, extra = lift(n,word,marker,s)
    replay(full,physical)
    return extra,len(physical)


def check():
    expected = (
        (0,1,4,9,15,21,27,34),
        (0,2,6,12,18,24,30,36),
        (0,3,8,14,20,26,32,39),
        (0,4,10,16,22,28,34,40),
    )
    tests = total_turns = 0
    for s, row in enumerate(expected):
        for j, claimed in enumerate(row):
            length, word = barrier(20,s,j)
            assert length == claimed
            extra, physical = run_witness(20,word,4,s)
            assert extra == s+2*j
            tests += 1
            total_turns += physical
    # Independent literal simulation for arbitrary signs, windings and circle sizes.
    rng = Random(680)
    for old in range(6,28):
        for j in range(100):
            s = rng.randint(-5,5)
            word = tuple(rng.choice((-1,1))*rng.randint(1,old) for _ in range(rng.randrange(46)))
            marker = rng.randrange(old+1)
            extra, physical = run_witness(old,word,marker,s)
            assert extra >= abs(s) and (extra-s)%2 == 0
            tests += 1
            total_turns += physical
    caps = {}
    for cap,s in product((36,37,38),range(4)):
        certified = []
        for length in range(35):
            if (s+length-cap)%2:
                continue
            # At the thresholds being tested it is enough to rule out the first overspend.
            h = (cap-length-s)//2+1
            if h > 0 and length < expected[s][min(h,7)]:
                certified.append(length)
        caps[cap,s] = max(certified)
    assert tuple(caps[37,s] for s in range(4)) == (25,26,25,26)
    assert tuple(caps[38,s] for s in range(4)) == (26,27,26,27)
    for cap in (36,37,38):
        print('21-site budget',cap,'20-site deletion bounds',*(caps[cap,s] for s in range(4)))
    print('Growing words replayed',tests,'physical turns',total_turns,flush=True)


COMMUTATIONS = {
    (0,6,28): (47888,75908), (1,5,25): (65461,100183),
    (2,5,28): (1054375,1471645), (3,4,23): (27411,37450),
    (5,4,25): (3805,4496), (6,4,26): (3805,4496),
}


def disjoint(first, second):
    return 4 <= (abs(first)-abs(second)) % 20 <= 16


def commute_controls():
    rng = Random(683)
    checks = words = moves = 0
    for _ in range(120):
        original = tuple(rng.choice((-1,1))*rng.randint(1,20) for _ in range(6))
        marker = rng.randrange(21)
        s = rng.randint(-10,10)
        board = list(range(20))
        for v in reversed(original):
            turn(board,abs(v)-1,4,-1 if v>0 else 1)
        full = embed_board(board,marker,s)
        assert old_board(full,marker,s+7) == [(j+1)%20 for j in board]
        assert old_board(full,marker,s-7) == [(j-1)%20 for j in board]
        # Enumerate the same orders by adjacent transpositions and by the
        # possible final occurrence in the partial order on the six moves.
        variants, stack = {original}, [original]
        while stack:
            word = stack.pop()
            for j in range(len(word)-1):
                if disjoint(word[j],word[j+1]):
                    other = word[:j]+(word[j+1],word[j])+word[j+2:]
                    if other not in variants:
                        variants.add(other)
                        stack.append(other)

        @lru_cache(None)
        def endings(word):
            if not word:
                return {()}
            return {prefix+(v,) for i,v in enumerate(word)
                    if all(disjoint(v,z) for z in word[i+1:])
                    for prefix in endings(word[:i]+word[i+1:])}

        assert endings(original) == variants
        endings.cache_clear()
        for word in variants:
            replay(board,word)
        candidate = min(variants)
        physical, _ = lift(20,candidate,marker,s)
        replay(full,physical)
        # Reverse a nonpivot turn; putting it back must sort after lifting.
        original_board = full.copy()
        sign = rng.choice((-1,1))
        slot = rng.randrange(3) + (sign < 0)
        preliminary = sign*(1+(marker-slot)%21)
        turn(original_board,abs(preliminary)-1,4,-1 if preliminary>0 else 1)
        source = original_board.index(full[marker])
        assert (full[marker]-source)%3 and (marker-source)%21 in (1,20)
        replay(original_board,[preliminary,*physical])
        words += len(variants)
        moves += len(physical)*2+1
        checks += 1
    return checks,words,moves


def check_commutations():
    with TemporaryDirectory() as directory:
        program = Path(directory)/'commuting-moves'
        build(Path(__file__).with_name('verify_marker_commutations.cpp'),program)
        for (s,h,length), count in COMMUTATIONS.items():
            row = subprocess.check_output([str(program),str(s),str(h),str(length)],text=True)
            match = re.fullmatch(r'Winding (\d+) height (\d+) length (\d+) nodes (\d+) prefixes (\d+) obstruction (\d+)\n',row)
            assert match and tuple(map(int,match.groups())) == (s,h,length,*count,0)
            print(row.strip(),flush=True)
    improved = {(s,h):length+1 for s,h,length in COMMUTATIONS}

    @lru_cache(None)
    def minimum(s,h):
        return max(improved.get((s,h),0), barrier(20,s,h)[0])

    expected = {
        36: (26,25,26,25,24,25,24,23,22,21,22,21,20,19,20,19,18,17,18),
        37: (27,26,27,26,25,24,25,24,23,22,23,22,21,20,19,20,19,18,17),
        38: (28,27,28,27,26,25,26,25,24,23,22,23,22,21,20,21,20,19,18),
    }
    for cap in expected:
        values = []
        for s in range(cap+1):
            for length in range(cap-s,-1,-2):
                h = (cap-s-length)//2+1
                if length < s+h or length < minimum(s,h):
                    values.append(length)
                    break
        assert tuple(values[:19]) == expected[cap]
        assert values[19:] == list(range(cap-19,-1,-1))
        print('Budget',cap,'winding thresholds 0 through 18',*values[:19],flush=True)

    # A chain of overlapping consecutive turns fixes its entire order.
    for s,h,length in ((2,5,29),(3,4,24)):
        found = False
        for step in (3,-3):
            for start in range(20):
                word = tuple(1+(start+i*step)%20 for i in range(length))
                extra,total = run_witness(20,word,0,s)
                assert all(not disjoint(u,v) for u,v in zip(word,word[1:]))
                if extra == s+2*h:
                    assert total == length+s+2*h
                    found = True
                    break
            if found:
                break
        assert found
    print('Independent commutation controls, sorted old words, physical turns',
          *commute_controls(),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--commutations',action='store_true',help='use commuting turns and every marker winding')
    args = parser.parse_args()
    if args.commutations:
        check_commutations()
    else:
        check()
