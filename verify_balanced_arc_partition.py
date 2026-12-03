"""Check the three-interval consequence of a small relative permutation defect."""
from bisect import bisect_right
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt
from random import Random

from verify_interval_discrepancy import source_discrepancy
from verify_interval_target_extrema import fast_defect


def crosses(e, f):
    a,b = e
    c,d = f
    return a < c < b < d or c < a < d < b


def split(p, k):
    n = len(p)
    boundaries = [i*n//k for i in range(k+1)]
    block = [bisect_right(boundaries, i)-1 for i in range(n)]
    counts = [[0]*k for _ in range(k)]
    for i,y in enumerate(p):
        counts[block[i]][block[y]] += 1
    weight = {(a,b): max(counts[a][b],counts[b][a])
              for a,b in combinations(range(k),2)}
    edges = set()
    losses = {}
    owner = {}
    for edge in sorted(weight,key=lambda e:(-weight[e],e)):
        conflict = next((old for old in sorted(edges) if crosses(edge,old)),None)
        if conflict is None:
            edges.add(edge)
        else:
            owner[edge] = conflict
            losses[conflict] = losses.get(conflict,0) + weight[edge]**2
    # Processing even the zero-weight edges completes a triangulation.
    assert len(edges)==2*k-3
    q = fast_defect(p)
    for a,b in edges:
        inside = range(a+1,b)
        outside = [i for i in range(k) if i<a or i>b]
        up = sum(counts[i][j] for i in inside for j in outside)
        down = sum(counts[j][i] for i in inside for j in outside)
        assert weight[a,b]*max(up,down) <= q
        assert losses.get((a,b),0) <= 2*q
    assert sum(losses.values()) <= 2*(k-3)*q
    for a,b,c in combinations(range(k),3):
        if max(b-a,c-b,k-c+a)*2 > k:
            continue
        if {(a,b),(b,c),(a,c)} <= edges:
            cuts = a,b,c
            break
    else:
        raise AssertionError('A triangulation must contain a centroid face')
    leaks = []
    for start,stop in zip(cuts,cuts[1:]+cuts[:1]):
        members = {i for i in range(n) if (block[i]-start)%k < (stop-start)%k}
        assert 2*len(members) < n+2
        actual = sum(p[i] not in members for i in members)
        endpoints = {start,stop}
        strict = sum(p[i] not in members and block[i] not in endpoints
                     and block[p[i]] not in endpoints for i in members)
        assert (actual-strict) <= 2*((n+k-1)//k)
        assert strict**2 <= (k*k//4)*sum(losses.values())
        side = (stop-start)%k
        lanes = {}
        squares = 0
        charges = {}
        for i in range(1,side):
            u = (start+i)%k
            for j in range(1,k-side):
                v = (stop+j)%k
                x = counts[u][v]
                if x == 0:
                    continue
                edge = tuple(sorted((u,v)))
                a,b = owner[edge]
                if counts[b][a] > counts[a][b]:
                    a,b = b,a
                # One of four fixed seams puts the crossing arrows in the same direction.
                for seam in (start,(stop+1)%k,stop,(start+1)%k):
                    if ((a-seam)%k < (b-seam)%k) == ((u-seam)%k < (v-seam)%k):
                        break
                else:
                    raise AssertionError('No boundary seam captures the assigned crossing')
                charges[seam] = charges.get(seam,0) + x*counts[a][b]
                squares += x*x
                lanes.setdefault(i-j,[]).append(x)
        assert all(total <= q for total in charges.values())
        assert squares <= sum(charges.values()) <= 4*q
        lane_squares = sum(sum(lane)**2 for lane in lanes.values())
        lane_crossings = (lane_squares-squares)//2
        assert all(total+lane_crossings <= q for total in charges.values())
        assert lane_squares <= 4*q
        assert sum(map(sum,lanes.values())) == strict
        assert strict**2 <= 4*(k-3)*q
        leaks.append(actual)
    discrepancy = source_discrepancy(p)
    assert 8*discrepancy >= n*(n-8-8*max(leaks))
    deficit = max(0,n*n-24*n-8*discrepancy)
    assert deficit**3 <= (8*n)**3*54*n*q
    return cuts


def thresholds(n, four_seams=False):
    top=n*n//4
    target=(top+4)//3
    overhead=min(Fraction(16*n+204,9),Fraction(67*n+1046+13*(n%2),45))
    qmax=int((top+overhead-3*(target+1))//1)
    # Each tested k is an independently sufficient choice.
    if four_seams:
        approx = round((4*n*n/qmax)**(1/3))
        radius = 3*isqrt(approx)+8
        choices = range(max(3,approx-radius),min(n,approx+radius)+1)
    else:
        choices = range(3,min(n,4*round(n**0.2)+12)+1)
    def leakage(k):
        radicand=(4 if four_seams else 2*(k*k//4))*(k-3)*qmax
        root=isqrt(radicand)
        return 2*((n+k-1)//k)+root+(root*root<radicand)
    lost,k=min((leakage(k),k) for k in choices)
    largest=(n-1)//8-1-lost
    return k,lost,largest


def check():
    if not __debug__:
        raise SystemExit('Run without -O.')
    count=0
    for n in range(3,9):
        for p in permutations(range(n)):
            # Vary the mesh on exhaustive small boards.
            k=3+((p[0]+2*p[1])%(n-2))
            split(p,k)
            count+=1
    rng=Random(613)
    for n in (13,21,32,47,69,104):
        for _ in range(36):
            p=list(range(n))
            rng.shuffle(p)
            split(p,rng.randint(3,min(26,n)))
            count+=1
    print('Checked weighted triangulations, crossings, leakages and discrepancy on boards:',count)
    shapes=0
    for n in range(3,74):
        for a in range(n//2+2):
            for b in range(n//2+2):
                c=n-a-b
                if min(a,b,c)<=0 or 2*max(a,b,c)>=n+2:
                    continue
                for t in range(a+1):
                    # A prefix or suffix wholly in the first part, or containing a whole neighbor.
                    error=max(t*(n-a),(a-t)*(n-a),b*(n-b-t),c*(b+t))
                    assert 8*error>=n*(n-8)
                    shapes+=1
    print('Centroid partition and seam configurations:',shapes)
    for n in (10**6,10**9,10**12,10**18):
        for name,improved in [('triangulation',False),('four boundary seams',True)]:
            mesh,lost,threshold = thresholds(n,improved)
            print(name,n,'mesh',mesh,'leakage',lost,'sufficient integer discrepancy',
                  threshold if threshold>=0 else 'vacuous')


if __name__=='__main__':
    check()
