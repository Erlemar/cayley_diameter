"""Choose variable widths of one to four heads in the three-zero packet sweep."""

from collections import deque
from functools import lru_cache
from itertools import product

from wrapped4_blocks import linear_ball


@lru_cache(None)
def local_actions():
    """Seven-site words for every group action, including borrowed padding."""
    # Twelve is more than sufficient for the 4^4 actions checked below.
    sorting = linear_ball(7,12)
    actions = {}
    for width in range(1,5):
        for profile in product(range(4), repeat=width):
            choices = []
            for pad in range(5-width):
                p = list(range(7))
                for j in reversed(range(width)):
                    i = pad+j
                    p.insert(i+profile[j],p.pop(i))
                word = tuple(-g for g in reversed(sorting[tuple(p)]))
                choices.append((len(word),pad,word))
            _,pad,word = min(choices)
            actions[profile] = (pad,word)
    return actions


def normalize(values):
    ranks = {v:i for i,v in enumerate(sorted({c//3 for c in values}))}
    return tuple(3*ranks[c//3]+c%3 for c in values)


@lru_cache(None)
def charge(normalized):
    table = local_actions()
    total = 0
    for h in {c//3 for c in normalized}:
        profile = tuple(min(3,max(0,c-3*h)) for c in normalized)
        total += 3*len(table[profile][1])-sum(profile)
    return total


def adaptive_finish(counts, cut):
    n = len(counts)
    assert n >= 7 and all(counts[(cut+i) % n] == 0 for i in range(3))
    heads = [counts[(cut+i) % n] for i in range(3,n)]
    cost, previous = [0], []
    for end in range(1,len(heads)+1):
        value, start = min((cost[j]+charge(normalize(heads[j:end])),j)
                           for j in range(max(0,end-4),end))
        cost.append(value)
        previous.append(start)
    groups = []
    end = len(heads)
    while end:
        start = previous[end-1]
        groups.append((cut+3+start,heads[start:end]))
        end = start
    result = []
    for level in range(0,max(counts),3):
        for start, values in groups:
            profile = tuple(min(3,max(0,c-level)) for c in values)
            pad, word = local_actions()[profile]
            for letter in word:
                j = (start+level-pad+abs(letter)-1) % n+1
                result.append(j if letter>0 else -j)
    assert 3*len(result)-sum(heads) == cost[-1] <= 9*len(heads)+6
    return result


def transitions(state):
    tail, costs = state
    # Leave room below, between, and above current distinct heights.
    heights = 1+max((c//3 for c in tail), default=-1)
    spaced = tuple(3*(2*(c//3)+1)+c%3 for c in tail)
    for h in range(2*heights+1):
        for residue in range(3):
            new = spaced+(3*h+residue,)
            difference = min(costs[-width]+charge(normalize(new[-width:]))
                             for width in range(1,len(new)+1))
            suffix = normalize(new[-3:])
            relative = tuple(v-difference for v in costs[-3:])+(0,)
            yield (suffix,relative), difference


def verify_potential():
    start = (), (0,)
    states = {start:0}
    queue = deque([start])
    edges = []
    while queue:
        state = queue.popleft()
        row = {}
        for dest,difference in transitions(state):
            if dest not in states:
                states[dest] = len(states)
                queue.append(dest)
            j = states[dest]
            row[j] = max(row.get(j,difference),difference)
        edges.append(tuple(row.items()))
    # Any feasible potential bounds the total of (cost increment - 9).
    potential = [None]*len(states)
    potential[0] = 0
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j,difference in edges[i]:
            candidate = potential[i]+difference-9
            assert candidate <= 6
            if potential[j] is None or candidate > potential[j]:
                potential[j] = candidate
                queue.append(j)
    assert potential[0] == 0 and max(potential) == 6
    assert all(potential[j] >= potential[i]+d-9
               for i,row in enumerate(edges) for j,d in row)
    assert (len(states),sum(map(len,edges))) == (8310,116733)
    print("Verified 8,310 states and 116,733 edges; maximum additive potential 6.")


if __name__ == "__main__":
    verify_potential()
