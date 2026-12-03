"""Independent checks for the ten-bin theorem and the all-size tile obstruction."""
from collections import Counter, deque
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, gcd

from agy_branch import verify_ten_twisted_triples as submitted


def inverse(p):
    out = [0]*len(p)
    for i, value in enumerate(p):
        out[value] = i
    return tuple(out)


def six_site_quotient():
    """Compare all labeled transitions into a fixed target against the four-class quotient."""
    units = tuple(permutations(range(3)))
    classes = ((0,), (1, 2), (3, 4), (5,))
    start = tuple(range(6))
    distance = {start: 0}
    queue = deque([start])
    while queue:
        p = queue.popleft()
        for at, step in product(range(3), (1, 3)):
            block = p[at:at+4]
            q = p[:at] + block[step:] + block[:step] + p[at+4:]
            if q not in distance:
                distance[q] = distance[p]+1
                queue.append(q)
    assert len(distance) == factorial(6)
    # For previous order u and desired order v, the required factor is u^{-1}v.
    factor = {(a, b): tuple(inverse(units[a])[x] for x in units[b]) for a,b in product(range(6),repeat=2)}
    for left, right, next_left, next_right in product(classes, repeat=4):
        costs = set()
        for a,b in product(next_left, next_right):
            costs.add(min(distance[tuple(3+x for x in factor[j,b])+factor[i,a]]
                          for i,j in product(left,right)))
        assert len(costs) == 1
    excess = {(i,j): distance[tuple(3+x for x in units[j])+units[i]]-3
              for i,j in product(range(6),repeat=2)}
    path = {(a,b,c): min(excess[a,u]+excess[units.index(factor[u,b]),c] for u in range(6))
            for a,b,c in product(range(6),repeat=3)}
    assert max(path.values()) == 5
    assert max(v for (a,b,c),v in path.items() if b==0) == 4
    print('Checked 256 class transitions, 216 path corrections and the identity relay')


def coarse_distance(y):
    """Use the independent ordinary footrule/inversion formula (529)."""
    n = len(y)
    values = []
    for shift in range(n):
        v = [(x-shift)%n for x in y]
        footrule = sum(abs(i-x) for i,x in enumerate(v))
        inversions = sum(x>z for i,x in enumerate(v) for z in v[i+1:])
        values.append(shift*(n-shift)-footrule+inversions)
    return max(values)


def hamiltonian_lifts(y):
    m = len(y)
    lifts = set()
    for p in range(m+1):
        v = [(x-p)%m for x in y]
        fixed = [i for i,x in enumerate(v) if i==x]
        negative = p - sum(x>i for i,x in enumerate(v))
        if 0 <= negative <= len(fixed):
            for neg in combinations(fixed,negative):
                lifts.add(tuple(x+p-m*(x>i or i in neg) for i,x in enumerate(v)))
    full = (1<<m)-1
    total = 0
    for w in lifts:
        neighbors = [0]*m
        for i,j in combinations(range(m),2):
            if w[i]>w[j] or w[j]>w[i]+m:
                neighbors[i] |= 1<<j
                neighbors[j] |= 1<<i
        assert sum(row.bit_count() for row in neighbors)==44

        @lru_cache(None)
        def closes(vertex, used):
            if used==full:
                return bool(neighbors[vertex]&1)
            return any(closes(j,used|1<<j) for j in range(1,m)
                       if (neighbors[vertex]&~used)&(1<<j))

        total += closes(0,1)
    return total


def apply_word(board, word):
    n = len(board)
    p = list(board)
    for move in word:
        assert 1<=abs(move)<=n
        a = abs(move)-1
        b,c,d = (a+1)%n,(a+2)%n,(a+3)%n
        if move<0:
            b,d=d,b
        p[a],p[b],p[c],p[d] = p[b],p[c],p[d],p[a]
    return p==list(range(n))


def replay_residuals():
    m,n = 10,30
    assert sum((m//gcd(i,m))**gcd(i,m)*factorial(gcd(i,m)) for i in range(m))//m==363288
    assert factorial(m)*6**m==219419659468800
    data = submitted.build_tile_lookup()
    histogram = Counter()
    hamiltonian = []
    for k,y in enumerate(submitted.ORBITS_16):
        assert coarse_distance(y)==22
        hamiltonian.append(hamiltonian_lifts(y))
        for exceptional,site in product((3,4,0) if k==12 else (3,4),range(m)):
            shapes=[5]*m
            shapes[site]=exceptional
            word=submitted.certify_orbit_shape(k,shapes,data)
            histogram[len(word)]+=1
            board=tuple(3*y[b]+x for b,s in enumerate(shapes) for x in submitted.UNITS[s])
            for shift, direction in product(range(m),(-1,1)):
                axis = 3*shift + (2 if direction<0 else 0)
                relabel = [(axis+direction*i)%n for i in range(n)]
                image = tuple(relabel[board[j]] for j in inverse(relabel))
                moves = []
                for step in word:
                    start = abs(step)-1 + (3 if direction<0 else 0)
                    moves.append(direction*(1 if step>0 else -1)*(relabel[start%n]+1))
                assert apply_word(image,moves)
                assert apply_word(inverse(image),[-x for x in reversed(moves)])
    assert min(hamiltonian)>=6 and sum(histogram.values())==330 and max(histogram)==75
    print('Hamiltonian lifts per residual orbit',hamiltonian)
    print('Original word lengths',sorted(histogram.items()),'isometry/inversion replays',40*sum(histogram.values()))


def obstruction():
    # r = 2a + 3b, with a four-bin and b six-bin tiles, s marked four-bin tiles.
    # Increasing r by six adds two ordinary six-bin tiles and preserves all deficits.
    for residue,(a,s) in enumerate(((3,2),(2,2),(4,1),(3,1),(2,1),(1,1))):
        r = next(r for r in range(4,10) if r%6==residue)
        assert (r-2*a)%3==0 and r>=2*a and 0<s<=a
        assert (r+a+s)%2==1
        lower = (3*a-s+2)//3
        lower += (1-r-lower)%2
        split = a-3*s
        assert split<=1<lower and (split==1)==(residue==2)
        print('r mod 6',residue,'split and unsplit offsets from 3r^2',split,lower)
    v=(0,2,1,4,3,6,5,8,7)
    y=tuple((i+4)%9 for i in v)
    assert coarse_distance(y)==16 and 9**2//4-4*(9-4)==0


if __name__=='__main__':
    six_site_quotient()
    replay_residuals()
    obstruction()
