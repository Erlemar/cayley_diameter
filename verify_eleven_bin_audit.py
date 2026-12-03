"""Independent layer counts, literal six-site prices and isometries for the 33-site certificate."""
from collections import Counter, deque
from itertools import permutations, product
from math import comb
from pathlib import Path

from agy_branch import verify_eleven_twisted_triples as submitted
from verify_five_run_steps import replay
from wrapped4_layers import arc_steps


def inversion(p):
    inverse = [0]*len(p)
    for i, j in enumerate(p):
        inverse[j] = i
    return tuple(inverse)


def full_range_layers(m):
    """At cut c, positive < c < positive + fixed enforces both tied extremes."""
    cap = m*m//4
    states = {(0, 0, 0): 1}
    counts = Counter()
    for k in range(m-1):
        for (height, negative, q), number in states.items():
            if height:
                continue
            p = k-negative
            for c in range(p+1, p+m-k):
                counts[c*(m-c)-q] += number*comb(m, k)
        states = arc_steps(states, cap)
    return counts


def compare_coarse():
    for m in range(3, 9):
        exact = Counter()
        for y in permutations(range(m)):
            residues = sorted((v-i)%m for i,v in enumerate(y))
            wraps = sum(residues)//m
            if not wraps or residues[m-wraps-1] != residues[m-wraps]:
                continue
            exact[submitted.circ_d2(y)] += 1
        assert exact == full_range_layers(m)
    counts = full_range_layers(11)
    # On a prime circle a nontrivial stabilizer forces the map to be a rotation.
    rotations = Counter(c*(11-c) for c in range(1,11))
    orbits = [(counts[t] + 10*rotations[t])//11 for t in range(22,31)]
    assert all((counts[t]-rotations[t])%11 == 0 for t in counts)
    assert orbits == [183336,131302,74486,31440,9060,1630,182,10,2]
    assert sum(counts[t] for t in range(22,31)) == 4745868
    print('Full-range cyclic classes', sum(orbits), 'labeled coarse orders', 4745868)


def literal_tiles(tiles):
    """Enumerate all 720 possible front endpoints in sigma P R_e Q = id."""
    id6 = tuple(range(6))
    distances = {id6: 0}
    queue = deque(distances)
    while queue:
        p = queue.popleft()
        for i,step in product(range(3),(-1,1)):
            four = p[i:i+4]
            other = p[:i]+four[step:]+four[:step]+p[i+4:]
            if other not in distances:
                distances[other] = distances[p]+1
                queue.append(other)
    assert len(distances)==720
    for shape, e, front, back in tiles.values():
        price = min(cost + distances[tuple(shape[i] for i in p[e:]+p[:e])]
                    for p,cost in distances.items())
        assert price == len(front)+len(back)
    print('Exact six-site prices', len(tiles), 'front endpoints tried per price', len(distances))


def isometries(tiles, cut_tiles, reversal):
    path=Path(submitted.__file__).with_name('eleven_bin_certificates.txt')
    _, best, hosts = submitted.load_and_verify_seed_certificates(path)
    # Record the physical endpoint tests the supplementary constructors perform.
    old=submitted.apply_circle_word
    examples=set()
    def record(board, word):
        result=old(board, word)
        if len(board)==33 and len(word)<=92 and result==tuple(range(33)):
            examples.add((tuple(board),tuple(word)))
        return result
    submitted.apply_circle_word=record
    try:
        rows=submitted.verify_step3_physical_33site_replays(tiles,cut_tiles,best,hosts,reversal)
        submitted.verify_step4_lower_witness(tiles)
    finally:
        submitted.apply_circle_word=old
    assert rows[0]==114 and rows[2]==92
    total=0
    for board, word in sorted(examples):
        for shift, direction in product(range(11),(-1,1)):
            axis=3*shift+(2 if direction<0 else 0)
            phi=tuple((axis+direction*i)%33 for i in range(33))
            image=tuple(phi[board[i]] for i in inversion(phi))
            moves=tuple(direction*(1 if v>0 else -1)*(1+phi[(abs(v)-1+(3 if direction<0 else 0))%33])
                        for v in word)
            replay(image,moves)
            replay(inversion(image),tuple(-v for v in reversed(moves)))
            total+=2
    print('Distinct 33-site board/word pairs',len(examples),'physical symmetry checks',total)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    compare_coarse()
    reversal, tiles, cut_tiles=submitted.verify_step1_algebra_and_burnside()
    literal_tiles(tiles)
    isometries(tiles,cut_tiles,reversal)
