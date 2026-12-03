"""Independent small checks of lifts and consecutive-window loads."""
from itertools import combinations, permutations
from random import Random

from wrapped4_edge_traffic import balanced_window_cover, minimum_lift_lanes


def brute_lifts(p):
    n = len(p)
    lengths = [(t-i)%n for i,t in enumerate(p)]
    q = n-sum(lengths)//n
    best = float('inf')
    for selected in combinations(range(n),q):
        disp = [d if i in selected else d-n for i,d in enumerate(lengths)]
        cost = sum(abs((j+disp[j]-i-disp[i])//n)
                   for i in range(n) for j in range(i+1,n))
        best = min(best,cost)
    return best


def check(p, exact=False):
    n = len(p)
    delta,windows = balanced_window_cover(p)
    direct = [0]*n
    for i,d in enumerate(delta):
        for j in range(max(0,d)):
            direct[(i+j)%n] += 1
    covered = [0]*n
    for s in windows:
        for j in range(3):
            covered[(s+j)%n] += 1
    assert len(windows)==(sum(direct)+2)//3 and all(x<=y for x,y in zip(direct,covered))
    if n%3==0:
        disp,loads = minimum_lift_lanes(p)
        lanes = [0]*3
        for i,d in enumerate(disp):
            for j in range(max(0,d)):
                lanes[(i+j)%3] += 1
        assert lanes==[sum(loads[r::3]) for r in range(3)]
        assert max(lanes)<=(n*n//4+2)//3
        assert [(i+d)%n for i,d in enumerate(disp)]==list(p)
        if exact:
            length = sum(abs((j+disp[j]-i-disp[i])//n) for i in range(n) for j in range(i+1,n))
            assert length==brute_lifts(p)


if __name__=='__main__':
    count = 0
    for n in range(4,9):
        for p in permutations(range(n)):
            check(p,n==6)
            count += 1
    rng = Random(231126)
    for j in range(900):
        n = rng.randrange(9,131)
        p = list(range(n))
        if j%2:
            rng.shuffle(p)
        else:
            for _ in range(n):
                k = rng.randrange(n)
                h = (k+rng.randrange(1,5))%n
                p[k],p[h] = p[h],p[k]
            b = n//2+rng.randrange(-2,3)
            p = [(v+b)%n for v in p]
        check(p,j<12 and n<=18)
    for n in range(4,154):
        p = [(i+n//2)%n for i in range(n)]
        disp,windows = balanced_window_cover(p)
        assert len(windows)==(n*n//4+2)//3
        if n%3==0:
            _,loads = minimum_lift_lanes(p)
            assert max(sum(loads[r::3]) for r in range(3))==(n*n//4+2)//3
    print('Verified',count,'full small inputs, 900 further inputs and 150 extremal rotations')
