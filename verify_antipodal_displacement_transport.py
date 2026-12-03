"""Check a fixed-destination diameter test using circular transport of the displacements."""
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import comb

from verify_fixed_label_bound import q_value
from verify_periodic_displacement import cyclic_distance, kernel
from verify_reflection_energy import best_lift, circular_triples


@cache
def doubled_transport(displacements):
    """Total optimal travel on a circle of 2n half-sites, including odd circumferences."""
    n=len(displacements)
    net=[0]*(2*n)
    for z in displacements:
        net[2*z]+=1
        net[(2*z+n)%(2*n)]-=1
    heights=[]
    flow=0
    for value in net:
        flow+=value
        heights.append(flow)
    assert flow==0
    center=sorted(heights)[n]
    cost=sum(abs(x-center) for x in heights)
    # A subset assignment is independent of the edge-flow formula.
    states={0:0}
    for x in displacements:
        following={}
        for mask,paid in states.items():
            for i,y in enumerate(displacements):
                if mask>>i&1:
                    continue
                target=mask|(1<<i)
                route=paid+cyclic_distance(2*x-2*y-n,2*n)
                if target not in following or route<following[target]:
                    following[target]=route
        states=following
    assert states[(1<<n)-1]==cost
    return cost


def controls():
    total=0
    for n in range(3,9):
        count=0
        for index,p in enumerate(permutations(range(n))):
            if n==8 and index%17:
                continue
            z=[(v-i)%n for i,v in enumerate(p)]
            mass=doubled_transport(tuple(sorted(z)))
            x2,x=best_lift([(-v-i)%n for i,v in enumerate(p)])
            gamma=Fraction(comb(n,3)-circular_triples(p),n)
            rho=gamma+Fraction(x2,n)
            q,t=min((q_value([(v+t)%n for v in p]),t) for t in range(n))
            z=[(a+t)%n for a in z]
            folded=Fraction(sum(kernel(2*a,n) for a in z),4*n)
            alpha=Fraction(sum(kernel(a,n) for a in z),n)-folded-Fraction(n*n,8)
            assert abs(alpha)<=Fraction(mass,4)
            moments=sum(kernel(2*(a+b),n)+kernel(2*(a-b),n) for a,b in zip(z,x))
            delta=Fraction(moments,8*n)-Fraction(n*n-4,24)
            assert abs(delta)<=Fraction(1,2)
            credit=sum(min(cyclic_distance(2*a,n),cyclic_distance(2*b,n)) for a,b in zip(z,x))
            assert q==Fraction(n-1,2)+delta+alpha+rho-Fraction(sum(map(abs,x)),2)+Fraction(credit,4)
            for d in (Fraction(1,2),Fraction(1)):
                if 4*d>=n:
                    continue
                # The balanced half is chosen in ordinary reflected coordinates.
                w=[(i+b)%n for i,b in enumerate(x)]
                leak=max(sum((w[(i+j)%n]-i)%n>=n//2 for j in range(n//2)) for i in range(n))
                a=sum(cyclic_distance(2*zj-n,2*n)<=4*d for zj in z)
                zeros=sum(cyclic_distance(zj,n)<=d for zj in z)
                assert zeros<=a+Fraction(mass,2*d)
                b=Fraction(a)*(1-4*d/n)
                assert b<=4*d+2 or b*b/4-(2*d+1)*b<=q
                loss=q-Fraction(n-2,2)+Fraction(mass,4)
                assert leak<=4*d.__ceil__()+a+Fraction(mass,4*d)+loss/d
            count+=1
        total+=count
    print('Labeled transport and half-interval controls',total,
          'independent minimum-cost assignments',doubled_transport.cache_info().currsize,flush=True)


def tail():
    # All terms are normalized by n or n^2.  Use d=v=n/400 and D=d+v.
    unit=Fraction(1,100000)
    w=Fraction(1,11000)
    d=Fraction(1,400)
    big=2*d
    intrinsic=Fraction(3,2)*unit+24*unit**2
    loss=unit+25*unit**2+w/2
    start=2*big+2*unit
    gap=Fraction(23,1000)*(1-2*big)-start
    assert gap>0 and gap**2>=start**2+4*intrinsic
    # At most two extra sites at each end in the partial half and one
    # additional exit if the chosen reflection interchanges two half widths.
    r=4*d+5*unit+Fraction(23,1000)+w/(2*d)+loss/d
    assert r<Fraction(3,40)
    assert 59*Fraction(3,40)+1214*unit <= 9*(1-unit)/2
    assert Fraction(3,40)+12*unit<=(1-unit)/2
    print('All prescribed phases for n >= 100000 and antipodal mean travel <= n/11000',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    tail()
    controls()
