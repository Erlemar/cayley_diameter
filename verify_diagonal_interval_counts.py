"""Check interval discrepancies, circular travel and periodic displacement counts."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import isqrt

from verify_fixed_label_bound import q_value
from verify_reflection_triple_bound import maximum_half_costs


def compositions(total, length):
    if length==1:
        yield (total,)
    else:
        for x in range(total+1):
            for tail in compositions(total-x,length-1):
                yield (x,)+tail


def heights(counts):
    out = [0]
    for a in counts[:-1]:
        out.append(out[-1] + a - 1)
    minimum = min(out)
    return [x - minimum for x in out]


def check_histogram(a, q=None):
    n = len(a)
    h = n // 2
    top = h * (n-h)
    norm = [min(i,n-i) for i in range(n)]
    g = [i*(n-i) for i in range(n)]
    H = heights(a)
    D = max(H)
    assert sum(a)==n and (sum(H)-n*(n-1)//2)%n==0
    assert [1+H[(i+1)%n]-H[i] for i in range(n)]==list(a)
    rho = min(sum(H),n*D-sum(H))
    assert D==max(sum(a[(i+j)%n]-1 for j in range(k)) for i in range(n) for k in range(n+1))
    for t in range(n):
        W = sum(x*norm[(i+t)%n] for i,x in enumerate(a))
        assert W-top==sum(x*(norm[(i+t-1)%n]-norm[(i+t)%n]) for i,x in enumerate(H))
        assert abs(W-top)<=min(h*D,rho)
        if n%2 and D%2==0:
            k=D//2
            assert top-2*k*h+k*(k-1)<=W<=top+2*k*h-k*k
        moment = sum((x-1)*g[(i+t)%n] for i,x in enumerate(a))
        assert abs(moment)<=top*D
        if q is not None:
            assert moment==n*q[t]-sum(q)
        for s in range(1,n+1):
            if n%s or any(a[i]!=a[(i+s)%n] for i in range(n)):
                continue
            reduced = 6*sum(a[i]*((i+t)%s)*(s-(i+t)%s) for i in range(s))-s*(s*s-1)
            assert 6*s*moment==n*reduced
            assert 6*moment>=-n*(s*s-1)


def small_controls():
    boards=histograms=0
    for n in range(3,9):
        seen=set()
        for p in permutations(range(n)):
            a=[0]*n
            for i,x in enumerate(p):
                a[(x-i)%n]+=1
            a=tuple(a)
            if a not in seen:
                check_histogram(a,[q_value([(x+t)%n for x in p]) for t in range(n)])
                seen.add(a)
            boards+=1
        histograms+=len(seen)
        if n<=7:
            # The endpoint congruence characterizes realizable displacement lists.
            # Independently enumerate compositions before comparing with permutations.
            actual={a for a in compositions(n,n) if sum(i*x for i,x in enumerate(a))%n==0}
            assert seen==actual
            for D in range(0,n,2) if n%2 else ():
                travel=[sum(x*min(i,n-i) for i,x in enumerate(a)) for a in seen if max(heights(a))==D]
                k,h=D//2,n//2
                assert (min(travel),max(travel))==(h*(h+1)-2*k*h+k*(k-1),h*(h+1)+2*k*h-k*k)
    print("Literal controls:",boards,"boards,",histograms,"distinct displacement histograms.",flush=True)


def histogram_counts(n, D, area):
    """Count cyclic height lists of the specified range and area, by missing residues."""
    result=Counter()
    for first in range(D+1):
        flags=int(first==0)+2*int(first==D)
        current=Counter({(first,first,flags,0):1})
        for _ in range(1,n):
            following=Counter()
            for (last,used,flags,missing),count in current.items():
                for x in range(max(0,last-1),min(D,area-used)+1):
                    mask=flags|int(x==0)|(2*int(x==D))
                    following[x,used+x,mask,missing+int(x<last)]+=count
            current=following
        for (last,used,flags,missing),count in current.items():
            if used==area and flags==3 and first>=last-1:
                result[missing+int(first<last)]+=count
    return result


def census():
    n=21
    result={0:Counter({0:1})}
    for D in range(2,7):
        row=histogram_counts(n,D,n)
        if D!=2:
            # Reversing the circle and complementing its heights takes mean 1 to D-1.
            high=histogram_counts(n,D,n*(D-1))
            assert row==high
            row+=high
        result[D]=row
    for D,row in result.items():
        print("Range",D,"histograms",sum(row.values()),"maximum missing",max(row),flush=True)
    union=sum(result.values(),Counter())
    assert {d:sum(v.values()) for d,v in result.items()}=={
        0:1,2:54169965,3:278781314,4:38618370,5:771960,6:42}
    assert (sum(union.values()),max(union),union[14])==(372341652,14,3)
    print("All 21-site histograms of mean distance at most one from an extreme:",sum(union.values()),
          "by missing residue count",sorted(union.items()),flush=True)
    return result


def periods_21():
    union=set()
    for s, expected in ((1,(1,110,110)),(3,(4,108,111)),(7,(246,98,119))):
        travels=[]
        count=0
        for block in compositions(s,s):
            a=block*(21//s)
            if sum(j*x for j,x in enumerate(a))%21:
                continue
            union.add(a)
            count+=1
            for t in range(21):
                travels.append(sum(x*min((j+t)%21,(-j-t)%21) for j,x in enumerate(a)))
        assert (count,min(travels),max(travels))==expected
    assert len(union)==249
    print("Nontrivially periodic 21-site histograms:",len(union),flush=True)


def finite_period_bound():
    # Fourteen repeats ensure s <= n/14. The radicand is below s*s+6*(n+25).
    end=40000
    rmax=1+isqrt((end//14)**2+6*(end+25))
    costs=maximum_half_costs(rmax)
    last_failure=0
    for n in range(21,end+1):
        # Maximize over divisors with at least fourteen repeats. An even board
        # cannot have a uniform difference histogram.
        divisors=[s for s in range(1,isqrt(n)+1) if n%s==0]
        period=max((s for x in divisors for s in (x,n//x) if n//s>=14 and (n%2 or s%2==0)),default=0)
        if not period:
            continue
        top=n*n//4
        target=(top+4)//3
        H=min(Fraction(16*n+204,9),Fraction(67*n+1046+13*(n%2),45))
        K=(top+H-3*(target+1)).__floor__()
        square=6*K+(period*period-1)-3*(n-1)
        r=int(n%2==0)+isqrt(max(0,square))
        if r>3 and (r>n//2-12 or top-n//2+costs[r]>=3*(target+1)):
            last_failure=n
    # For n >= end use r <= 1 + sqrt((n/14)^2 + 6(n+25)) <= 3n/40.
    # The polynomial is the squared inequality after subtracting 1 on both sides.
    def polynomial(n):
        return (3*n-40)**2*196-1600*(n*n+1176*(n+25))
    assert polynomial(end)>0 and polynomial(end+1)>polynomial(end)
    assert 59*3*end+40*1214<=9*20*(end-1) and 3*end+500<=20*end
    assert last_failure==11984
    print("Last circumference outside the fourteen-repeat test:",last_failure,flush=True)
    return last_failure


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    small_controls()
    census()
    periods_21()
    finite_period_bound()
