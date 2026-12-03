"""Check the all-offset prescribed-block bound and its four highest adjacent layers."""
from collections import Counter, defaultdict
from itertools import permutations
from math import comb

from verify_binary_adjacent_maxima import adjacent_bfs
from verify_partial_adjacent_maxima import defect


def width_score(n, k, e, b):
    s = min(k, (e-b)%n, (b-e)%n)
    return b*(n-b)-k*s+comb(s,2)


def bound(n, k, e, inversions=0):
    """Return the leftmost best width and the integral four-turn bound from (312)."""
    assert 1 <= k <= n//2 and 0 <= e <= n//2 and 0 <= inversions <= comb(k,2)
    b = max(e,min(n//2,n-k-e-1))
    numerator = 45*(width_score(n,k,e,b)+inversions) + 67*n+1046+13*(n-2*b)
    return b, numerator//135


def coefficients(m):
    return [1,comb(m,2),2*comb(m,3)+2*comb(m,4),
            6*comb(m,4)+10*comb(m,5)+5*comb(m,6)]


def width_checks():
    count = 0
    for n in range(4, 102):
        h = n//2
        for k in range(1,h+1):
            for e in range(h+1):
                predicted, cap = bound(n,k,e)
                scores = [width_score(n,k,e,b) for b in range(n)]
                weighted = [45*m+13*abs(n-2*b) for b,m in enumerate(scores)]
                assert scores[predicted] == max(scores)
                assert predicted == weighted.index(max(weighted))
                assert cap == (max(weighted)+67*n+1046)//135
                if k >= n-2*e+3:
                    assert max(s for b,s in enumerate(scores) if b != e) <= e*(n-e)-4
                count += 1
    assert bound(1000,80,460,69) == (460,83_334)
    assert bound(1000,80,460,70) == (460,83_335)
    print('Weighted width maxima checked', count, flush=True)


def small_permutations():
    for n in range(4,9):
        h=n//2
        hist=defaultdict(Counter)
        for p,dist in adjacent_bfs(n).items():
            for k in range(1,h+1):
                first=min(p[:k])
                if set(p[:k]) != set(range(first,first+k)) or first>h:
                    continue
                y=tuple(x-first for x in p[:k])
                inversions=sum(x>z for i,x in enumerate(y) for z in y[i+1:])
                b,_=bound(n,k,first,inversions)
                assert dist <= width_score(n,k,first,b)+inversions
                if not inversions:
                    hist[k,first][dist]+=1
        for k in range(1,h+1):
            for e in range(h+1):
                b,_=bound(n,k,e)
                assert max(hist[k,e])==width_score(n,k,e,b)
                if k>=n-2*e+3:
                    assert [hist[k,e][e*(n-e)-j] for j in range(4)]==coefficients(n-k)
    for m in range(2,9):
        counts=Counter(defect(p) for p in permutations(range(m)))
        assert [counts[j] for j in range(4)]==coefficients(m)
    print('Literal adjacent graphs through eight sites and four defect coefficients verified.',flush=True)


def parity_distances():
    for area in range(60,121):
        upper=(area+4)//3
        for j in range(4):
            length=area-j
            lower=length//3+length%3
            signed=upper-(upper-length)%2
            assert signed-lower == (2 if (area%3,j) in {(0,3),(2,2)} else 0)
    assert [q//3+q%3 for q in (247,246,245,244)]==[83,82,83,82]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    width_checks()
    small_permutations()
    parity_distances()
