"""Prove the population-difference-twelve bound for ordered lifts with two extra crossings."""
from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from itertools import product
from pathlib import Path

import verify_tight_ring_two_surplus as prior
from verify_tight_ring_one_surplus import action_price, choice, shape

D=12
# Each entry gives the negative width after two successive zeros, the following
# ordinary widths, and the two words supported on the corresponding finite line.
ADJACENT_WORDS=(
    (1,(1,1),(4,5),(-3,-2,-3,4)),
    (1,(1,2),(1,4,3),(4,3,-5)),
    (1,(2,2),(-5,4),(5,-3,-3,1,-4,-7)),
    (2,(1,1),(-3,-5),(4,2,2,-5)),
    (2,(1,2),(-3,-5),(-3,-4,-5,2,-6,4)),
)


def single_interval(a):
    assert a>=1
    reference=(0,1)+tuple(2+x for x in prior.component(a,0))
    corrected=tuple((1 if x==0 else 2 if x==1 else 0 if x==2 else x) for x in reference)
    assert corrected==(1,2,a+2,0,*range(3,a+2))
    return corrected


def literal_prices():
    prices={}
    for a,widths,front,back in ADJACENT_WORDS:
        q=3+len(widths)
        v=prior.attach(single_interval(a),widths)
        n=len(v)
        assert all(1<=abs(g)<=n-3 for g in front+back)
        prior.physical([(x+q)%n for x in v],list(front)+list(prior.shifted(back,q,n)))
        prices[q,v]=len(front)+len(back)
    return prices


@cache
def additional_words():
    data={}
    file=Path(__file__).with_name('tight_ring_difference_twelve_words.txt.gz')
    for row in decompress(file.read_bytes()).decode().splitlines():
        head,front,back=row.split('|')
        q,*ranks=map(int,head.split())
        v=tuple(ranks)
        n=len(v)
        f,b=tuple(map(int,front.split())),tuple(map(int,back.split()))
        assert 0<q<n and sorted(v)==list(range(n)) and (q,v) not in data
        assert all(1<=abs(g)<=n-3 for g in f+b)
        prior.physical([(x+q)%n for x in v],list(f)+list(prior.shifted(b,q,n)))
        data[q,v]=len(f)+len(b)
    assert (len(data),sum(data.values()))==(375,8040)
    return data


def ordered_price(v,q):
    return min(prior.price(v,q),additional_words().get((q,v),10**6))


def threshold(m):
    # At n=2m+12 this equals 3 B_n - m(m+12) + 2.
    area=m*(m+D)
    return 3*((area+40)//3)-area+2


@cache
def marked(a,widths):
    seq=((a,1),)+tuple((x,0) for x in widths)
    q,k,v=shape(seq)
    turns=min(choice(seq)[0],prior.price(v,q))
    return q,k,3*turns-q*k


@cache
def joined(parts):
    """Threefold cost above area, for the cheapest consecutive binary grouping."""
    if len(parts)==1:return parts[0][2]
    q=sum(x[0] for x in parts)
    k=sum(x[1] for x in parts)
    costs=[]
    for i in range(1,len(parts)):
        left,right=parts[:i],parts[i:]
        u=sum(x[0] for x in left)
        a=sum(x[1] for x in left)
        costs.append(joined(left)+joined(right)+prior.error(u,k-a)+prior.error(q-u,a))
    return min(costs)


def circle(parts):
    parts=tuple(p for p in parts if p[0])
    return min(joined(parts[i:]+parts[:i]) for i in range(len(parts)))


def excess(widths):
    return sum(x-1 for x in widths if x is not None)


@cache
def portions(a,gap,weight):
    fixed=tuple(x for x in gap if x is not None)
    assert gap[:len(fixed)]==fixed
    result=[]
    for h in range(len(gap)%3,len(fixed)+1,3):
        s=(len(gap)-h)//3
        w=weight-excess(fixed[:h])
        assert w>=0 and (s or not w)
        line=(3*s,3*s+w,3*prior.line_charge(w,0,s%2)) if s else (0,0,0)
        result.append((marked(a,fixed[:h]),line))
    assert result
    return result


def two_markers(patterns):
    counts=Counter()
    largest=Counter()
    for m,allowed in patterns.items():
        assert max(len(xs) for _,xs in allowed)<=5
        for (a,xs),(b,ys) in product(allowed,repeat=2):
            for g,h in product(range(12),repeat=2):
                rows=4+g+h
                if (rows-m)%6:continue
                widths=[None]*rows
                for i,x in [(i,v) for i,v in enumerate((0,a)+xs)]+[(2+g+i,v) for i,v in enumerate((0,b)+ys)]:
                    j=i%rows
                    if widths[j] not in (None,x):break
                    widths[j]=x
                else:
                    if widths.count(0)!=2:continue
                    left,right=tuple(widths[2:2+g]),tuple(widths[4+g:])
                    total=D+2-(a-1)-(b-1)
                    for w in range(excess(left),total-excess(right)+1):
                        if (None not in left and w!=excess(left)) or (None not in right and total-w!=excess(right)):continue
                        A=portions(a,left,w)
                        B=portions(b,right,total-w)
                        value=min(circle(first+second) for first in A for second in B)
                        assert value<=threshold(m),(m,a,xs,b,ys,g,h,w,value)
                        largest[m]=max(largest[m],value)
                        counts[m]+=1
    print('Separate zeros, configurations by m mod 6',sorted(counts.items()),'maxima',sorted(largest.items()),flush=True)
    assert sum(counts.values())==11500 and largest=={5:35,6:30,7:35}


def adjacent(patterns):
    prices=literal_prices()
    checked=0
    maximum=Counter()
    for m,allowed in patterns.items():
        for a,xs in allowed:
            if 0 in xs:continue
            candidates=[]
            for h in range(m%3,len(xs)+1,3):
                q,k=3+h,a+sum(xs[:h])
                v=prior.attach(single_interval(a),xs[:h])
                n=q+k
                turns=min(prior.price(v,q),prices.get((q,v),10**6))
                if n<=8:turns=min(turns,action_price(tuple((x+q)%n for x in v)))
                w=D+2-(a-1)-excess(xs[:h])
                candidates.append(prior.overhead(m,q,k,turns,w,0))
            value=min(candidates)
            assert value<=threshold(m),(m,a,xs,value)
            maximum[m]=max(maximum[m],value)
            checked+=1
    assert checked==17
    print('Adjacent zeros, patterns',checked,'maxima',sorted(maximum.items()),flush=True)


def zero_free(m,maximum,width):
    """After deletion, any circular width word avoiding a sufficient factor is a closed walk."""
    bad=set()
    for xs in product(range(1,maximum+1),repeat=width):
        if excess(xs)>D:continue
        for h in range((3,4,2)[m%3],width+1,3):
            part=xs[-h:]
            seq=tuple((x,0) for x in part)
            q,k,v=shape(seq)
            turns=min(choice(seq)[0],prior.price(v,q))
            if prior.overhead(m,q,k,turns,D-excess(part),0)+18<=threshold(m):break
        else:bad.add(xs)
    before=len(bad)
    while bad:
        incident={x[:-1] for x in bad}&{x[1:] for x in bad}
        remaining={x for x in bad if x[:-1] in incident and x[1:] in incident}
        if remaining==bad:break
        bad=remaining
    assert bad<={(1,)*width}
    print('No zeros, representative m',m,'alphabet',maximum,'width',width,'bad factors before and after trimming',before,len(bad),flush=True)


def run():
    failures=[]
    totals=prior.check_difference(D,ordered_failures=failures,skip_peaks=True,ordered_prices=ordered_price)
    signature=Counter((m,z) for m,z,a,x,w,Z,lim in failures)
    assert signature=={(5,0):4,(7,0):1,(5,2):8,(6,2):2,(7,2):12}
    patterns=defaultdict(set)
    for m,z,a,x,w,Z,limit in failures:
        assert limit==threshold(m) and w>=9
        if z:patterns[m].add((a,x))
        else:assert (m==5 and a<=3) or (m==7 and a==2)
    print('Initial ordered enumeration',totals,'remaining',len(failures),flush=True)
    zero_free(5,3,8)
    zero_free(7,2,7)
    adjacent(patterns)
    two_markers(patterns)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    run()
