"""Check fixed-target four-turn guarantees within every orbit of destination rotations."""
from fractions import Fraction as F
from itertools import product
from math import comb

from verify_boundary_selection import allowance
from verify_complete_diagonal_bounds import ONE, ZERO
from verify_reflection_energy import adjacent_bfs, best_lift, circular_triples, radius_bound


def adjacent_controls():
    boards=0
    for n in range(3,9):
        h=n//2
        dist=adjacent_bfs(tuple(range(n)))
        top=n*n//4-h
        for p in dist:
            opposite=comb(n,3)-circular_triples(p)
            near=min(dist[tuple((y+s)%n for y in p)] for s in range(n))
            assert n*near+opposite<=n*top
            energy,delta=best_lift([(y-i)%n for i,y in enumerate(p)])
            assert 12*energy<=n*(n*n-(1 if n%2 else 4))
            w=tuple((i+x)%n for i,x in enumerate(delta))
            crossings=[sum((w[(j+k)%n]-j)%n>=h for k in range(h)) for j in range(n)]
            assert sum(crossings)==sum(map(abs,delta))
            leaks=[]
            for c in range(n):
                q=[(c-y)%n for y in w]
                leaks.append(min(sum((q[(j+k)%n]-j)%n>=h for k in range(h)) for j in range(n)))
            assert min(leaks)<=min(crossings) and 2*sum(leaks)<=2*sum(crossings)+(n if n%2==0 else 0)
            boards+=1
    print('Adjacent quotient stability and aligned half counts',boards,flush=True)


PACKET_EXCESS = (
    (6,6,6,6,6,6), (12,15,15,17,19,14), (24,24,24,23,25,23),
    (27,27,27,26,25,26), (42,42,42,41,43,41), (51,48,48,50,52,50),
    (60,60,60,59,58,59),
)


def finite_phase(n, required, sharp, plain, guarded):
    h,top=n//2,n*n//4
    peak=-1
    for b in range(n):
        s=n-b-1
        excess=min(allowance(b)+allowance(s), guarded[b]+plain[s],
                   (67*n+1046+13*abs(2*b-n))//45)
        if b*(n-b)+excess>=required:
            peak=max(peak,top-h-required+excess)
    if peak<0:
        return True
    r=2*radius_bound(n,peak)//n
    if sharp and r<=3:
        return True
    if r>6:
        return False
    width=6 if r==0 else 10 if r==1 else max(3*r,r+6)
    return h>=width and top-h+max(row[n%6] for row in PACKET_EXCESS[:r+1])<required


def arithmetics():
    plain=[ZERO[i] if i<len(ZERO) else allowance(i) for i in range(1000)]
    guarded=[ONE[i] if i<len(ONE) else allowance(i) for i in range(1000)]
    failures=[]
    for n in range(12,1000):
        top=n*n//4
        f=top-n//2
        assert finite_phase(n,3*((f+60)//3+1),False,plain,guarded)
        if n<120 and not finite_phase(n,3*((top+4)//3+1),True,plain,guarded):
            failures.append(n)
    assert max(failures)==94
    # For n >= 1000 the candidate width has |2b-n| < 3.1 sqrt(n).
    assert F(31,10)**2>F(82,9)
    assert F(67,45)+F(13*31,450*31)+F(1046,45000)<F(31,20)
    assert 24*F(31,20*1000)<F(1,25)
    assert 2*F(31,20)*(1+F(25,24))<7
    assert max(max(row) for row in PACKET_EXCESS)==60
    # Uniform constants for n >= 100,000. All inequalities have already been divided by n.
    N=100000
    L=F(9,1000)
    # 2 ceil(sqrt(H))+3 <= 2 sqrt(H)+5.
    assert (L-F(5,N))**2>=4*(F(16,9*N)+F(204,9*N*N))
    loss=F(1,N)+F(25,N*N)
    assert (F(1,10)+L)**2<6*(F(1,480)-loss)
    safe=F(3,8)
    assert safe**3+3*L*safe**2+2*L*L*safe+L*L<6*(F(1,100)-loss)
    assert (F(22,475)+F(1,2*N))/F(3,40)<1-safe
    print('Uniform quotient additive constant 60; every orbit meets B from 95;',
          'fraction at least 3/8 and consecutive fraction at least 1/10 from 100000.',flush=True)


def gap_controls():
    tests=0
    for k in range(1,7):
        for gaps in product(range(1,8),repeat=k):
            n=sum(gaps)
            for width in range(1,5):
                certified=sum(max(0,g-width) for g in gaps)
                assert sum(g**3 for g in gaps)<=width*width*n+2*width*width*certified+3*width*certified**2+certified**3
                tests+=1
    print('Integer gap erosion controls',tests,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    arithmetics()
    gap_controls()
    adjacent_controls()
