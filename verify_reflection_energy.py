"""Check the affine quadratic identity for circular adjacent length and nearest reflections."""
from argparse import ArgumentParser
from collections import deque
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt

from verify_reflection_triple_bound import maximum_half_costs
from wrapped4_general import minimum_lift


def circular_triples(p):
    n = len(p)
    return sum((p[j]-p[i]) % n > (p[k]-p[i]) % n for i,j,k in combinations(range(n),3))


def balanced_energy(p):
    return sum((x-i)**2 for i,x in enumerate(minimum_lift(p)))


def best_lift(residues):
    """Find a centered lift minimizing the squared cost over all phases."""
    n = len(residues)
    best = None
    chosen = None
    for cut in set(residues):
        values = [(x-cut) % n for x in residues]
        total = sum(values)
        assert total % n == 0
        centered = [x-total//n for x in values]
        score = sum(x*x for x in centered)
        if best is None or score < best:
            best,chosen = score,centered
    return best,chosen


def truncated_travel(r,m):
    active=min(r,2*(m//2))
    return active*active+active%2+2*(r-active)*m


def radius_bound(n,gamma):
    upper=int(3*gamma)
    while 8*upper<n*n:
        new=int(gamma*(1+Fraction(n*n,n*n-8*upper)))
        if new>=upper:
            break
        upper=new
    return upper


def exit_bound(n,variation,complete=False):
    h,top=n//2,n*n//4
    cap=(top+4)//3
    allowance=min(Fraction(16*n+204,9),Fraction(67*n+1046+13*(n%2),45))
    q=(top+allowance-3*(cap+1)).__floor__()
    gamma=q+variation-Fraction(n-1,2)
    return exits_at_gamma(n,gamma,complete)


def exits_at_gamma(n,gamma,complete=False):
    h=n//2
    if gamma<0:
        return 0
    radius=radius_bound(n,gamma)
    r=min(isqrt(2*radius),(radius+h-1)//h+isqrt(int(n*gamma/h)))
    if complete:
        if radius<h+1:
            return 0
        r=min(r,1+isqrt(2*(radius-h-1)+1))
    while r:
        # The last odd breakpoint before the increase in the left side falls
        # below the slope of the right side. Any single threshold is safe.
        j=max(1,r-radius//h)
        m=min(h,2*((j+1)//2)-1)
        if h*truncated_travel(r,m)<=n*gamma+(2*m-n%2)*radius:
            break
        r-=1
    return r+(n%2==0)


def periods(limit,repetitions):
    largest=[0]*(limit+1)
    for s in range(1,limit//repetitions+1):
        for n in range(s*repetitions,limit+1,s):
            if n%2 or s%2==0:
                largest[n]=s
    return largest


def cutoffs():
    limit=20000
    c=Fraction(1,480)+Fraction(1,limit)+Fraction(25,limit**2)
    u=c*(1+1/(1-24*c))
    # At n >= limit, gamma <= c n^2 and the reflected radius <= u n^2.
    # The ceilings for the lost labels and the even-size correction cost at most two.
    hratio=Fraction(limit-1,2*limit)
    gap=Fraction(3,40)-u/hratio-Fraction(2,limit)
    assert 24*c<1 and gap>0 and gap**2>=c/hratio
    assert 59*Fraction(3,40)*limit+1214<=Fraction(9*(limit-1),2)
    assert 59*Fraction(3,40)<Fraction(9,2) and 3*limit//40<=limit//2-12
    costs=maximum_half_costs(1550)
    cases=[('complete',0,799),('discrepancy',300,1274),('discrepancy',200,1840),
           ('discrepancy',150,3172),('discrepancy',125,7510),('discrepancy',120,11284),
           ('period',14,1316),('period',12,1704),('period',11,2178),('period',10,3280),
           ('period',9,9882)]
    for kind,number,expected in cases:
        last=0
        sizes=range(21,1285,2) if kind=='complete' else range(21,limit)
        widths=periods(limit,number) if kind=='period' else None
        for n in sizes:
            h,top=n//2,n*n//4
            variation=0
            if kind=='period':
                if not widths[n]:
                    continue
                variation=Fraction(widths[n]**2-1,6)
            if kind=='discrepancy':
                variation=Fraction((n//number)*top,n)
            r=exit_bound(n,variation,kind=='complete')
            if r<=3 or (r<=h-12 and 59*r+1214<=9*h):
                continue
            if r>h-12 or top-h+costs[r]>=3*((top+4)//3+1):
                last=n
        assert last==expected
        print('Last size outside the half-interval test',kind,number,last,flush=True)


def adjacent_bfs(start):
    dist = {start:0}
    queue = deque([start])
    while queue:
        p = queue.popleft()
        for i in range(len(p)):
            j = (i+1) % len(p)
            if p[i] == p[j]:
                continue
            q = list(p)
            q[i],q[j] = q[j],q[i]
            q = tuple(q)
            if q not in dist:
                dist[q] = dist[p]+1
                queue.append(q)
    return dist


def run(max_n=8):
    count = phases = 0
    for n in range(3,max_n+1):
        dist = adjacent_bfs(tuple(range(n)))
        for p,length in dist.items():
            triples = circular_triples(p)
            energy = balanced_energy(p)
            assert n*length == triples+energy
            family = [tuple((c-y)%n for y in p) for c in range(n)]
            nearest = min(dist[q] for q in family)
            w=family[0]
            opposite=comb(n,3)-triples
            optimum,displacements=best_lift([(y-i)%n for i,y in enumerate(w)])
            assert n*(length+nearest) == comb(n,3)+energy+optimum
            assert optimum == min(balanced_energy(q) for q in family)
            assert n*nearest <= 3*opposite
            assert sum((((b-a)%n)-((j-i)%n))**2 for i,a in enumerate(w) for j,b in enumerate(w))==2*n*opposite
            assert n*n*opposite>=optimum*(n*n-8*nearest)
            tau=tuple((i+x)%n for i,x in enumerate(displacements))
            assert dist[tau]==nearest and max(map(abs,displacements))<=n//2
            h=n//2
            r=max(sum((tau[(j+k)%n]-j)%n>=h for k in range(h)) for j in range(n))
            for m in range(1,h+1):
                assert h*truncated_travel(r,m)<=opposite+(2*m-n%2)*nearest
            count += 1
            phases += n
    print('Physical permutations and distance-to-reflection comparisons',count,phases,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--cutoffs',action='store_true')
    args=parser.parse_args()
    run()
    if args.cutoffs:
        cutoffs()
