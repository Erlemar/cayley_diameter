"""Exact words for antipodal triple-bin permutations with compatible directions."""

from functools import lru_cache
from itertools import permutations
import random

from wrapped4_blocks import linear_ball
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, shifted, undo


IDENTITY = (0,1,2)
FORWARD = (1,2,0)
BACKWARD = (2,0,1)
SWAP = (3,4,5,0,1,2)


@lru_cache(None)
def end_words():
    table = linear_ball(6,12)
    result = {}
    for u in permutations(range(3)):
        inv = (0,1,*(u.index(i)+2 for i in range(3)),5)
        first = tuple(inv[v] for v in SWAP)
        last = tuple(SWAP[v] for v in inv)
        result[u] = (undo(table[first]),undo(table[last]))
    return result


def compatible_directions(shape):
    """Choose a balanced assignment of directions for the shifted triple blocks."""
    m = len(shape)
    if m % 2 or m < 4 or any(tuple(sorted(u)) != IDENTITY for u in shape):
        raise ValueError("Expected an even number of at least four three-site permutations.")
    # Each changed bin demands opposite directions at its two ends. A
    # three-cycle fixes which end moves right. An involution allows either.
    graph = [[] for _ in shape]
    demands = {}
    for i,u in enumerate(shape):
        j = (i+1) % m
        if u == IDENTITY:
            continue
        graph[i].append(j)
        graph[j].append(i)
        if u in (FORWARD,BACKWARD):
            demands[i] = 1 if u == FORWARD else -1

    visited = set()
    options = {0:{}}
    for root in range(m):
        if root in visited:
            continue
        relative, stack = {root:1}, [root]
        while stack:
            i = stack.pop()
            for j in graph[i]:
                if j not in relative:
                    relative[j] = -relative[i]
                    stack.append(j)
                else:
                    assert relative[j] == -relative[i]
        visited.update(relative)
        extended = {}
        for flip in (1,-1):
            part = {i:d*flip for i,d in relative.items()}
            if any(i in demands and part[i] != demands[i] for i in part):
                continue
            gain = sum(v>0 for v in part.values())
            for count,used in options.items():
                if count+gain <= m//2:
                    extended[count+gain] = {**used,**part}
        options = extended
    if m//2 not in options:
        return None
    return tuple(options[m//2][i] for i in range(m))


def antipodal_word(shape, directions=None):
    """Build a word of length 3s² plus one per local transposition.

    Its length is exact for zero or one transposition. The construction
    needs a compatible balanced direction choice; it raises ValueError
    if the local three-cycles impose contradictory direction requirements.
    """
    shape = tuple(map(tuple,shape))
    m = len(shape)
    signs = compatible_directions(shape) if directions is None else directions
    if signs is None:
        raise ValueError("This interval assignment has no compatible directions.")
    assert len(signs) == m and set(signs) == {-1,1} and sum(signs) == 0
    s, n = m//2,3*m
    first = [i for i in range(m) if signs[i]==1 and signs[(i+1)%m]==-1]
    last = {(i+s) % m:i for i in range(m) if signs[i]==-1 and signs[(i+1)%m]==1}
    assert all(u==IDENTITY or ((i in first and u!=BACKWARD) or
               ((i+s)%m in last and u!=FORWARD)) for i,u in enumerate(shape))
    table = end_words()
    keys = [i+s*signs[i] for i in range(m)]
    word = []

    def change(i):
        j = (i+1) % m
        period = m if j==0 else 0
        keys[i],keys[j] = keys[j]+period,keys[i]-period

    def emit(i, local):
        word.extend(shifted(local,3*i-2,n))

    for i in first:
        emit(i,table[shape[i]][0])
        change(i)
    # Sort to the configuration just before the disjoint final crossings.
    for i,v in enumerate(keys):
        if v%m in last:
            keys[i] += 1
        elif (v-1)%m in last:
            keys[i] -= 1
    for _ in range(s*s-len(first)-len(last)):
        i = next(i for i in range(m) if keys[i] > keys[(i+1)%m]+(m if i==m-1 else 0))
        change(i)
        emit(i,table[IDENTITY][0])
    assert keys == list(range(m))
    for i,original in last.items():
        emit(i,table[shape[original]][1])
    odd = sum(u not in (IDENTITY,FORWARD,BACKWARD) for u in shape)
    assert len(word) == 3*s*s+odd
    return word


def verify():
    rng = random.Random(7312)
    odd = [u for u in permutations(range(3)) if u not in (IDENTITY,FORWARD,BACKWARD)]
    tested = moves = 0
    for s in range(2,20):
        m,n = 2*s,6*s
        for case in range(16):
            if case < 2:
                shape = [FORWARD,BACKWARD]*s
                if case:
                    shape[0] = (1,0,2)
            else:
                signs = [1,-1]*s
                rng.shuffle(signs)
                shape = []
                for i in range(m):
                    sign = signs[i]
                    choices = [IDENTITY]
                    if sign != signs[(i+1)%m]:
                        choices += [FORWARD if sign>0 else BACKWARD,*odd]
                    shape.append(rng.choice(choices))
            path = antipodal_word(shape)
            p = [(3*i+v+3*s) % n for i,u in enumerate(shape) for v in u]
            assert [v%n for v in apply_affine(p,path)] == list(range(n))
            if case < 2:
                lift = minimum_lift(p)
                length = sum(abs((b-a)//n) for i,a in enumerate(lift) for b in lift[i+1:])
                assert length == 9*s*s-4*s+case and len(path) == 3*s*s+case
            tested += 1
            moves += len(path)
    print(f"{tested} antipodal words checked, {moves:,} moves, through n=114.")


if __name__ == "__main__":
    verify()
