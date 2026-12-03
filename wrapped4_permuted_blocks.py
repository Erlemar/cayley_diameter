"""Sort a coarse permutation of equal blocks with certified local internal patterns."""

from collections import Counter, deque
from functools import cache
from itertools import permutations
import random

from wrapped4_blocks import exchange
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_intervals import check
from wrapped4_triple_tiles import parity, small


def transposition_length(perm):
    seen = set()
    cycles = 0
    for i in range(len(perm)):
        if i in seen:
            continue
        cycles += 1
        while i not in seen:
            seen.add(i)
            i = perm[i]
    return len(perm)-cycles


def paired_permutation(perm):
    return tuple(2*v+d for v in perm for d in (1, 0))


def paired_bound(perm):
    """Return cyclic adjacent length, the cycle-count bound, and the selected offset."""
    r = len(perm)
    tau = paired_permutation(perm)
    w = minimum_lift(tau)
    offset = max(v-i for i,v in enumerate(w))
    assert offset%2 == 1
    h = (offset-1)//2
    rank = sum(transposition_length(tuple((v-h-j)%r for v in perm)) for j in (0,1))
    assert rank >= r-1 and (rank-(r-1))%2 == 0
    bound = offset*(2*r-offset)-rank
    length = sum(outgoing_counts(w))
    assert length <= bound <= r*r-r+(r%2)
    return length,bound,offset


def adjacent_word(perm):
    """Sort the degree-zero minimum lift by adjacent descents on the periodic line."""
    n = len(perm)
    w = minimum_lift(perm)
    for _ in range(sum(outgoing_counts(w))):
        for i in range(n):
            j = (i+1)%n
            period = n if not j else 0
            if w[i] > w[j]+period:
                w[i],w[j] = w[j]+period,w[i]-period
                yield i
                break
        else:
            raise AssertionError("A nonterminal minimum lift has an adjacent descent.")
    assert w == list(range(n))


def compose(perm, tiles):
    """Allow any local permutation for which the caller supplies a half-offset certificate."""
    r = len(perm)
    if len(tiles) != r or not r or sorted(perm) != list(range(r)):
        raise ValueError("One certificate per macro block and a permutation of those blocks are required.")
    size = len(tiles[0][0])
    if size%6 or any(len(t[0]) != size or t[1]*2 != size for t in tiles):
        raise ValueError("The blocks need a common six-divisible size and half-size offsets.")
    c,n = size//6,r*size
    first,back,source = [],[],[]
    for i,(s,_,a,z) in enumerate(tiles):
        destination = perm[i]*size
        source.extend(destination+v for v in s)
        first.extend(shifted(a,i*size,n))
        back.extend(shifted(z,destination,n))
    # Each of the paired macro entries has been replaced by c ordered physical triples.
    route = tuple(c*v+j for v in paired_permutation(perm) for j in range(c))
    middle = []
    for i in adjacent_word(route):
        middle.extend(exchange(3*i,3,3,n))
    base,_,_ = paired_bound(perm)
    assert len(middle) == 3*c*c*base
    return source,first+middle+back


@cache
def local_six():
    """All 720 two-part local certificates at half offset, with BFS-optimal lengths."""
    root = tuple((i+3)%6 for i in range(6))
    paths = {root: ((), ())}
    queue = deque([root])
    while queue:
        state = queue.popleft()
        a,c = paths[state]
        for i in range(3):
            for direction in (1,-1):
                move = direction*(i+1)
                win = state[i:i+4]
                right = state[:i]+win[direction:]+win[:direction]+state[i+4:]
                left = tuple(i+(v-i+direction)%4 if i <= v < i+4 else v for v in state)
                for child,words in ((right,(a,c+(move,))), (left,((move,)+a,c))):
                    if child not in paths:
                        paths[child] = words
                        queue.append(child)
    result = {}
    for state,(a,c) in paths.items():
        sigma = tuple(state.index(i) for i in range(6))
        result[sigma] = (sigma,3,a,c)
    return result


def verify():
    six = local_six()
    levels = Counter()
    for tile in six.values():
        check(tile)
        levels[len(tile[2])+len(tile[3])] += 1
    assert dict(levels) == {0:1,1:12,2:87,3:294,4:272,5:54}
    checked = 0
    for r in range(2,9):
        for perm in permutations(range(r)):
            paired_bound(perm)
            checked += 1
    rng = random.Random(137749)
    cases = moves = 0
    for r in range(2,15):
        for k in (4,6):
            for mode in range(4):
                p = rng.sample(range(r),r)
                blocks = []
                extra = 0
                for i in range(r):
                    s = tuple(rng.randrange(6) for _ in range(k))
                    if mode < 2 and i >= mode and parity(s):
                        s = ((0 if s[0] in (1,2,5) else 1),)+s[1:]
                    extra += parity(s)
                    blocks.append(small(s,k//2))
                values,w = compose(p,blocks)
                n = len(values)
                assert [v%n for v in apply_affine(values,w)] == list(range(n))
                length,_,_ = paired_bound(p)
                assert len(w) == 3*(k//2)**2*(r+length)+extra
                if r%2 == 0 and extra <= 1:
                    assert len(w) <= n*n//12+1
                cases += 1
                moves += len(w)
    keys = list(six)
    for r in range(2,28):
        tiles = [six[rng.choice(keys)] for i in range(r)]
        p = rng.sample(range(r),r)
        values,w = compose(p,tiles)
        n = len(values)
        assert [v%n for v in apply_affine(values,w)] == list(range(n))
        cases += 1
        moves += len(w)
    print(f"{len(six)} six-site internal permutations. {checked:,} coarse permutations checked through eight blocks. "
          f"{cases} full sorting words and {moves:,} four-cycle moves replayed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
