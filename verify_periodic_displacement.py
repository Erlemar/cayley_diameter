"""Check fixed-site diameter bounds from a single repeating displacement histogram."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import isqrt
from random import Random

from verify_fixed_label_bound import q_value
from verify_periodic_diagonal_pair import repeats, threshold
from verify_reflection_energy import best_lift, circular_triples, exits_at_gamma, radius_bound
from verify_reflection_triple_bound import maximum_half_costs


def kernel(x, s):
    r = x % s
    return r*(s-r)


def cyclic_distance(x, s):
    return min(x % s, -x % s)


def antipodal_bound(n, q, d):
    """Maximum count with displacement within d of n/2, under intrinsic defect q."""
    h = n//2
    base = 2*d+1
    opposite = base+isqrt(base*base+4*q)
    return min(n, h*opposite//(h-d))


def double_exits(n, q):
    h = n//2
    twice_loss = 2*q-n+2
    if twice_loss < 0:
        return 0
    # Three nearby choices suffice for the stated finite thresholds.
    guesses = {isqrt(n)//divisor+offset for divisor in (2,3) for offset in (-1,0,1)}
    guesses.update((0,1))
    return min(1+4*d+antipodal_bound(n,q,d)+twice_loss//(2*(d+1))
               for d in guesses if d>=0 and 2*d<h)


def gamma_bound(n, k, q):
    s = n//k
    loss = q-Fraction(n-1,2)+Fraction(s%2==0,2)
    if loss < 0:
        return loss
    coefficient = Fraction(k-2,k)-Fraction(2*(k%2),k*k)
    bound = min(loss/coefficient, q-Fraction(n-1,2)+Fraction(s*s-1,6))
    if k%2 and bound>0:
        # The variance bound improves monotonically with the current gamma bound.
        while 8*radius_bound(n,bound)<n*n:
            radius = radius_bound(n,bound)
            refined = Fraction(k-2,k)-Fraction(n*n,k*k*(n*n-8*radius))
            if refined<=0 or loss/refined>=bound:
                break
            bound = loss/refined
    return bound


def cutoffs():
    limit = 20000
    last = {k:0 for k in (2,3,4,5,6,7,8,9)}
    costs = maximum_half_costs(1600)
    # For k >= 4 the uniform coefficient is at least 1/2. Large repetition
    # counts are already covered from 1317 by (855).
    for n in range(21,limit):
        q = threshold(n)
        h = n//2
        for k in range(2, min(n,13 if n>=1317 else n)+1):
            if n%k or (n%2==0 and (n//k)%2):
                continue
            r = (double_exits(n,q) if k==2 else
                 exits_at_gamma(n,gamma_bound(n,k,q),n==k))
            if r<=3 or (r<=h-12 and 59*r+1214<=9*h):
                continue
            if r>h-12 or n*n//4-h+costs[r]>=3*((n*n//4+4)//3+1):
                for key in last:
                    if key<=k:
                        last[key]=n
    # For n >= 20000 all k >= 3 give gamma <= 9(n+25) <= n^2/480.
    assert 9*480*(limit+25)<limit**2 and 480*9<2*limit
    # In the double case put d=floor(sqrt(n)/2).  The antipodal count
    # is at most 3.75 sqrt(n) and the final r is at most 8 sqrt(n).
    root=140
    assert root**2<=limit
    tail_root=Fraction(1,root)
    b=1+tail_root
    assert b*b+6+96*tail_root**2 < Fraction(8,3)**2
    assert (b+Fraction(8,3))/(1-tail_root)<Fraction(15,4)
    assert 2+Fraction(15,4)+2*(1+25*tail_root**2)+tail_root<8
    assert 59*8*root+1214 <= 9*root*root//2 and 59*8<=9*root
    assert 8*root<=root*root//2-12
    assert last=={2:9968,3:2424,4:1272,5:1170,6:1044,7:1008,8:960,9:954}
    print('Last size outside the sufficient fixed-site test by minimum repetitions',last,flush=True)
    return last


def control(p, full=True):
    n = len(p)
    differences = [(y-i)%n for i,y in enumerate(p)]
    multiplicities = Counter(differences)
    order = repeats([multiplicities[j] for j in range(n)])
    if order<2:
        return 0
    gamma = Fraction(circular_triples([(-y)%n for y in p]),n)
    variance,x = best_lift([(-y-i)%n for i,y in enumerate(p)])
    v = Fraction(variance,n)
    rho = gamma+v
    ordered = sorted(x,reverse=True)
    assert all(2*sum(ordered[:j])<=j*(n-j) for j in range(1,n+1))
    defects = [q_value([(y+t)%n for y in p]) for t in range(n)]
    phases = range(n) if full else [defects.index(min(defects))]
    for k in range(2,order+1):
        if order%k:
            continue
        s=n//k
        for t in phases:
            z=[a+t for a in differences]
            d0=Fraction(sum(kernel(a+b,s)+kernel(a-b,s) for a,b in zip(z,x)),2*n)
            delta=d0-Fraction(s*s-1,6)
            assert abs(delta)<=Fraction(s%2==0,2)
            credit=sum(min(cyclic_distance(a,s),cyclic_distance(b,s)) for a,b in zip(z,x))
            d=Fraction(sum(kernel(a,s) for a in z),n)
            assert n*(d-d0)==s*credit-sum(kernel(b,s) for b in x)
            assert defects[t]==gamma+Fraction(n-1,2)+d-Fraction(s*s-1,6)
            assert defects[t]>=Fraction(n-1,2)+delta+(1-Fraction(2,k))*gamma-(k%2)*v/(k*k)
            if k!=2:
                assert gamma<=gamma_bound(n,k,defects[t])
                continue
            assert defects[t]==Fraction(n-1,2)+delta+rho-Fraction(sum(map(abs,x)),2)+Fraction(credit,2)
            for width in range((s+1)//2):
                a=sum(cyclic_distance(e-s,n)<=width for e in z)
                assert sum(cyclic_distance(e,s)<=width for e in z)==2*a
                assert a<=antipodal_bound(n,defects[t],width)
                assert sum(abs(b)>=s-width for b in x)<=4*width
            tau=[(i+b)%n for i,b in enumerate(x)]
            leaks=max(sum((tau[(i+j)%n]-i)%n>=s for j in range(s)) for i in range(n))
            assert leaks+1<=double_exits(n,defects[t])
    return 1


def controls():
    every=periodic=0
    for n in range(3,9):
        for p in permutations(range(n)):
            periodic+=control(p)
            every+=1
    large=0
    random=Random(49211)
    for k,a in ((5,2),(7,3),(8,3),(9,2),(12,7),(14,5)):
        for s in (2,3,4):
            for _ in range(3):
                sigma=list(range(s))
                random.shuffle(sigma)
                shifts=[random.randrange(k) for j in sigma]
                p=[sigma[i%s]+s*((a*(i//s)+shifts[i%s])%k) for i in range(k*s)]
                assert sorted(p)==list(range(len(p)))
                large+=control(p,False)
    print('Literal boards',every,'with periodic differences',periodic,'larger examples',large,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    cutoffs()
    controls()
