"""Check the wrapped four-turn cap for permutations with prescribed affine agreements."""
from collections import deque
from math import gcd, isqrt

from verify_interval_target_extrema import fast_defect
from verify_modular_affine import base_defect


def physical_price(n, adjacent_limit):
    """Maximize the canonical-width estimate over the two possible optimal widths."""
    limit = min(n*n//4, adjacent_limit)
    assert 0 <= limit
    t = isqrt(n*n-4*limit)
    t -= (t-n) % 2
    def width_price(t):
        area = (n*n-t*t)//4
        return (45*min(area,limit)+67*n+1046+13*t)//135
    return min((9*limit+16*n+204)//27, max(width_price(t),width_price(min(n,t+2))))


def agreement_price(n, defect, changes):
    fixed = n-changes
    top = n*n//4
    edit_distance = max(0,top-(fixed*fixed+3)//4)
    return physical_price(n, top-defect+edit_distance)


def largest_radius(n, defect):
    cap = (n*n//4+4)//3
    lo, hi = -1, n+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if agreement_price(n,defect,mid) <= cap:
            lo = mid
        else:
            hi = mid
    return lo


def check_metric():
    comparisons = 0
    for n in range(3,9):
        start = tuple(range(n))
        distances = {start: 0}
        queue = deque([start])
        while queue:
            p = queue.popleft()
            for i in range(n):
                j = (i+1)%n
                v = list(p)
                v[i],v[j] = v[j],v[i]
                v = tuple(v)
                if v not in distances:
                    distances[v] = distances[p]+1
                    queue.append(v)
        for a in range(2,n-1):
            if gcd(a,n) != 1:
                continue
            q = base_defect(n,a)
            for c in range(n):
                affine = tuple((a*i+c)%n for i in range(n))
                for p, distance in distances.items():
                    f = sum(i==j for i,j in zip(affine,p))
                    edit_distance = max(0,n*n//4-(f*f+3)//4)
                    assert distance <= n*n//4-q+edit_distance
                    comparisons += 1
    print('Labeled adjacent-distance comparisons with affine boards',comparisons,flush=True)
    width_checks = 0
    for n in range(12,81):
        for limit in range(n*n//4+1):
            direct = max((45*min(limit,b*(n-b))+67*n+1046+13*abs(2*b-n))//135
                         for b in range(n))
            assert physical_price(n,limit) == min(direct,(9*limit+16*n+204)//27)
            width_checks += 1
    print('Two-width maxima compared to every width',width_checks,flush=True)


def check_cutoffs():
    last_miss = [0,0,0]
    total = 0
    for n in range(21,260):
        defects = [(base_defect(n,a),a) for a in range(2,n-1) if gcd(n,a)==1]
        q,a = min(defects)
        assert q == fast_defect([(a*i)%n for i in range(n)])
        for j,s in enumerate((3,4,5)):
            if agreement_price(n,q,s) > (n*n//4+4)//3:
                last_miss[j] = n
        total += len(defects)
    assert last_miss == [67,77,87]
    # For s <= 5 the edit costs at most 5n/2 adjacent swaps.
    # From 260 the quadratic defect alone pays this and (109).
    n = 260
    assert 3*n*n-72*1661 >= 180*n+8*(16*n+204)
    assert 3*(2*n+1) > 180+8*16
    print('Multipliers tested on 21 through 259 sites',total,'all-size cutoffs',[k+1 for k in last_miss])
    for n in (100,240,500,1000,1001,10000,1000000):
        if n <= 1001:
            q = min(base_defect(n,a) for a in range(2,n-1) if gcd(n,a)==1)
        else:
            q = (n*n+23)//24-1661
        radius = largest_radius(n,q)
        print('Sites, certified changes for non-dihedral affine boards',n,radius)
        if n == 1000:
            assert radius == 115


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check_metric()
    check_cutoffs()
