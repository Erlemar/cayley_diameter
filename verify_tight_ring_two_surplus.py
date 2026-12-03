"""Check the two-extra-crossing theorem for arbitrary population size and internal order."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from gzip import decompress
from itertools import permutations
from pathlib import Path
from random import Random

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_one_surplus import BULK, action_price, bulk_bounds, choice, component
from verify_tight_ring_ordered_tiles import basic_price, exchange, physical, shifted
from verify_tight_ring_two_surplus_lines import ROWS, verify as verify_line_bounds

C=(0,12,25)
HERE=Path(__file__).resolve().parent
DISORDER=((True,False),(False,True),(True,True))


def ordinary_peak(k,a,swap_positive,swap_negative):
    n=k+2
    p=list(range(n))
    p[0],p[a]=a+1,k+1
    neg=[i for i in range(n) if i not in (0,a)]
    targets=[i for i in range(n) if i not in (a+1,k+1)]
    for i,y in zip(neg,targets):p[i]=y
    if swap_positive:p[0],p[a]=p[a],p[0]
    if swap_negative:p[a+1],p[a+2]=p[a+2],p[a+1]
    return tuple(p)


def classify():
    total=Counter()
    for n in range(2,10):
        for v in permutations(range(n)):
            if any(i==x for i,x in enumerate(v)):continue
            positives=sum(i<x for i,x in enumerate(v))
            if sum(max(i-x,0) for i,x in enumerate(v))!=n-positives+2:continue
            at=0;highest=-1;types=[]
            for i,x in enumerate(v):
                highest=max(highest,x)
                if highest!=i:continue
                f=tuple(y-at for y in v[at:i+1]);at=i+1
                sources=[z for z,y in enumerate(f) if y>z]
                q=len(sources);k=len(f)-q
                e=sum(f[z]-z for z in sources)-k
                if e<2:
                    assert q==e+1 and f==component(k,f[0] if e else 0)
                elif q==2:
                    _,a=sources
                    assert 1<=a<k and f in [ordinary_peak(k,a,s,t) for s in (False,True) for t in (False,True)]
                else:
                    assert q==3 and sources[0]==0
                    _,a,b=sources
                    assert (f[0],f[a],f[b])==(a,b,k+2)
                    neg=[y for z,y in enumerate(f) if y<z]
                    assert neg==sorted(neg)
                if e:types.append((q,e))
            total[tuple(types)]+=1
    assert total=={((2,1),(2,1)):53,((3,2),):144,((2,2),):304}
    print('Two-surplus line permutations through nine sites',dict(total),flush=True)


def error(a,b):
    return 3*rectangle_cost(a,b)-a*b


@cache
def peak_chart(k,a):
    if k>6:return 10000
    n=k+2
    return max(action_price(tuple((x+2)%n for x in ordinary_peak(k,a,s,t)))
               for s,t in ((True,False),(False,True),(True,True)))


def disordered(d,m,k,a,x):
    # The k+2 interval is the only exceptional one. x is the ordinary width on its right.
    u,v=a-1,k+1-a
    L=min(a,k-a)
    z=int(u==0)
    pos=9 if L==1 else 2*L+13
    repair=18+9+pos
    r=m%3
    if r==0:
        triple=12-4*(k+x)+error(u,1)+error(v,1)+error(k,1)+error(x,2)
        return 3*d+min(12*z,triple)+repair
    if r==1:
        baseline=12*z+min(C[r],16-4*max(2,u,v))
        if z:baseline=min(baseline,12*z+4)
        return 3*d+baseline+repair
    pair=13-4*k+error(u,1)+error(v,1)
    local=13-5*k+3*peak_chart(k,a)
    return 3*d+min(pair+repair,local)


def ordered(d,m,z,a):
    # When a zero occurs, pick its last occurrence in a string, and take its positive successor a.
    r=m%3
    base=12*z+C[r]+18
    if z and r==1:base=min(base,12*z+4+18)
    if z and r==1:base=min(base,12*z-6+error(m+d,1)+18)
    if z and r==2:
        # The actual complementary population is at least m-z-1, hence at least
        # two for m>=5. Keep the rectangle error at its exact residue.
        bulk=m+d-a
        e=error(2,bulk) if bulk else 0
        score=12*z-3-4*a+error(a,1)+e+18
        if a==1:score-=24
        base=min(base,score)
    return 3*d+base


def attach(v,widths):
    out=list(v)
    for width in widths:
        start=len(out)
        out.extend(start+x for x in component(width,0))
    return tuple(out)


def inverse(p):
    result=[0]*len(p)
    for i,j in enumerate(p):result[j]=i
    return tuple(result)


@cache
def edge_price(p):
    """Move a consecutive interval of extreme ranks to its correct end by a stable exchange."""
    if not p:return 0
    n=len(p)
    left=p.index(0)
    right=p.index(n-1)
    best=10**6
    for size in range(1,n+1):
        rest=tuple(x-size for x in p if x>=size)
        best=min(best,rectangle_cost(left,size)+edge_price(rest))
        if left+size==n or p[left+size]!=size:break
    for size in range(1,n+1):
        rest=tuple(x for x in p if x<n-size)
        best=min(best,rectangle_cost(n-1-right,size)+edge_price(rest))
        if right<size or p[right-size]!=n-1-size:break
    return best


@cache
def pure_price(v,q):
    n=len(v)
    p=tuple((x+q)%n for x in v)
    back=tuple((p[(i+q)%n]-q)%n for i in range(n))
    return min(edge_price(p),edge_price(inverse(p)),edge_price(back),edge_price(inverse(back)))


def edge_word(p,at,host):
    if not p:return []
    n=len(p)
    left,right=p.index(0),p.index(n-1)
    def cross(a,b,start):
        return exchange(a,b,start,host) if a and b else []
    for size in range(1,n+1):
        rest=tuple(x-size for x in p if x>=size)
        if rectangle_cost(left,size)+edge_price(rest)==edge_price(p):
            return cross(left,size,at)+edge_word(rest,at+size,host)
        if left+size==n or p[left+size]!=size:break
    for size in range(1,n+1):
        rest=tuple(x for x in p if x<n-size)
        span=n-1-right
        if rectangle_cost(span,size)+edge_price(rest)==edge_price(p):
            return cross(size,span,at+right-size+1)+edge_word(rest,at,host)
        if right<size or p[right-size]!=n-size-1:break
    raise AssertionError('No edge attaining the computed price')


def physical_controls():
    rng=Random(211128)
    examples=turns=0
    for n in range(2,19):
        for _ in range(8):
            p=list(range(n))
            rng.shuffle(p)
            for a in range(3):
                host=max(6,n+2)
                board=list(range(host))
                board[a:a+n]=[a+x for x in p]
                word=edge_word(tuple(p),a,host)
                assert len(word)<=edge_price(tuple(p))
                physical(board,word)
                examples+=1
                turns+=len(word)
    print('Guarded edge-extraction replays',examples,'physical turns',turns,flush=True)


@cache
def word_bank():
    data={}
    total=0
    for line in decompress((HERE/'tight_ring_two_surplus_words.txt.gz').read_bytes()).decode().splitlines():
        head,front,back=line.split('|')
        q,*v=map(int,head.split())
        v=tuple(v)
        n=len(v)
        f,b=tuple(map(int,front.split())),tuple(map(int,back.split()))
        assert sorted(v)==list(range(n)) and 1<=q<n and (q,v) not in data
        assert all(1<=abs(g)<=n-3 for g in f+b)
        physical([(x+q)%n for x in v],list(f)+list(shifted(b,q,n)))
        data[q,v]=len(f)+len(b)
        total+=data[q,v]
    print('Additional two-part charts',len(data),'physical turns',total,flush=True)
    return data


def price(v,q):
    return min(pure_price(v,q),word_bank().get((q,v),10**6))


def parity_bound(cap,parity):
    return cap-(cap-parity)%2


@cache
def triple_charge(weight,zero):
    """Triples have charge length minus negative population."""
    k=3+weight-zero
    worst=-k
    for a in range(k+1):
        for b in range(k-a+1):
            widths=(a,b,k-a-b)
            if widths.count(0)!=zero:continue
            turns=basic_price(widths)
            if zero:turns=min(turns,price(attach((),widths),3))
            else:turns=min(turns,choice(tuple((x,0) for x in widths))[0])
            worst=max(worst,turns-k)
    bound=min(worst,(56-k)//3)
    if zero:bound=min(bound,k)
    else:
        basic=1 if weight==0 else weight-1 if weight<=2 else weight-2
        bound=min(bound,basic)
        if weight<len(BULK):bound=min(bound,BULK[weight][1])
    return parity_bound(bound,k)


@cache
def regular_line(w,p):
    """Upper charge at positive excess w and parity p of the number of triples."""
    best=BULK[w][p] if w<len(BULK) else w+p
    if w<2:return best
    for threshold in range(1,w+1):
        worst=-10**6
        for left in range(threshold):
            for mid in range(threshold-left,w-left+1):
                right=w-left-mid
                for lp in (0,1):
                    rp=(p-1-lp)%2
                    L=regular_line(left,lp)
                    R=regular_line(right,rp)
                    charge=L+triple_charge(mid,0)+R
                    # Joining the middle to either non-total side gives strictly smaller weight.
                    if right:charge=min(charge,regular_line(left+mid,1-lp)+R)
                    if left:charge=min(charge,L+regular_line(mid+right,1-rp))
                    worst=max(worst,charge)
        best=min(best,worst)
    return best


@cache
def line_charge(w,z,p):
    transfer=ROWS[z][w][p] if w<len(ROWS[z]) else 10**6
    if not z:return min(transfer,regular_line(w,p))
    assert z==1
    # Split at the unique triple with a zero width.
    worst=max(regular_line(a,lp)+triple_charge(e,1)+regular_line(w-e-a,(p-1-lp)%2)
              for e in range(w+1) for a in range(w-e+1) for lp in (0,1))
    best=min(transfer,w+3*z+1,worst)
    for threshold in range(1,w+1):
        worst=-10**6
        for a in range(threshold):
            for mid in range(threshold-a,w-a+1):
                b=w-a-mid
                for left_zero,middle_zero,right_zero in ((1,0,0),(0,1,0),(0,0,1)):
                    for lp in (0,1):
                        rp=(p-1-lp)%2
                        L=line_charge(a,left_zero,lp)
                        R=line_charge(b,right_zero,rp)
                        val=L+triple_charge(mid,middle_zero)+R
                        if b:val=min(val,line_charge(a+mid,1-right_zero,1-lp)+R)
                        if a:val=min(val,L+line_charge(mid+b,1-left_zero,1-rp))
                        worst=max(worst,val)
        best=min(best,worst)
    return parity_bound(best,w-z-p)


def tails(w,z,count,maximum):
    if not count:
        yield ()
        return
    for a in range(0 if z else 1,min(maximum,w+1)+1):
        for rest in tails(w-max(a-1,0),z-int(a==0),count-1,maximum):
            yield (a,)+rest


def overhead(m,q,k,turns,w,z):
    p=((m-q)%6)//3
    return 3*turns-q*k+2*((q*(w-z))%3)+3*line_charge(w,z,p)


@cache
def joined_peak(k,a,widths):
    q=2+len(widths)
    turns=max(price(ordinary_peak(k,a,b,c),2) for b,c in DISORDER)
    turns=min(turns,peak_chart(k,a))
    if q==2:return turns
    x=widths[0]
    left=rectangle_cost(k,1)+rectangle_cost(x,2)
    if q==3:return turns+left
    assert q==4
    y=widths[1]
    return turns+min(left+rectangle_cost(k+x,1)+rectangle_cost(y,3),
                     rectangle_cost(x,1)+rectangle_cost(y,1)+rectangle_cost(k,2)+rectangle_cost(x+y,2))


def terminal(kind,m,par1,par2,widths,w,z,limit,ordered_prices=None):
    if kind=='ordered':
        zeros,a=par1,par2
        j=int(zeros>0)
        q=1+j+len(widths)
        k=a+sum(widths)
        repair=9 if zeros else 18
        seq=((a,j),)+tuple((x,0) for x in widths)
        cap=(limit-overhead(m,q,k,0,w,z)-repair)//3
        return choice(seq)[0]<=cap or (ordered_prices or price)(attach(component(a,j),widths),q)<=cap
    k,a=par1,par2
    q=2+len(widths)
    cap=(limit-overhead(m,q,k+sum(widths),0,w,z))//3
    if q<=4 and joined_peak(k,a,widths)<=cap:return True
    return all(price(attach(ordinary_peak(k,a,b,c),widths),q)<=cap for b,c in DISORDER)


def check_difference(d, *, ordered_failures=None, skip_peaks=False, ordered_prices=None):
    counts=Counter()
    def inspect(kind,m,a,b,w,z,need,maximum,limit):
        for widths in tails(w,z,need,maximum):
            counts[kind]+=1
            if kind=='peak' and disordered(d,m,a,b,widths[0] if widths else 1)<=limit:continue
            rem=w-sum(max(x-1,0) for x in widths)
            zeros=z-widths.count(0)
            if terminal(kind,m,a,b,widths,rem,zeros,limit,ordered_prices):continue
            q=(3,4,2)[m%3]
            assert m>=q+3
            for extra in tails(rem,zeros,3,maximum):
                counts['extended']+=1
                w2=rem-sum(max(x-1,0) for x in extra)
                z2=zeros-extra.count(0)
                if terminal(kind,m,a,b,widths+extra,w2,z2,limit,ordered_prices):continue
                if kind=='ordered' and ordered_failures is not None:
                    ordered_failures.append((m,a,b,widths+extra,w2,z2,limit))
                else:
                    raise AssertionError((d,m,kind,a,b,widths,extra,w2,z2,limit))
    for m in range(5,11):
        area=m*(m+d)
        limit=3*((area+d*d//4+4)//3)-area+2
        q=(3,4,2)[m%3]
        # At twelve only the three genuinely disordered peak pairings are asserted.
        for z in (range(3) if d>=13 or ordered_failures is not None else ()):
            for a in range(1 if z else 2,d+z+2):
                counts['reference']+=1
                if ordered(d,m,z,a)<=limit:continue
                inspect('ordered',m,z,a,d+z-(a-1),z-int(z>0),
                        q-1-int(z>0),a if not z else d+z+1,limit)
        if skip_peaks:continue
        for k in range(2,d+3):
            for a in range(1,k):
                inspect('peak',m,k,a,d-k+2,0,q-2,d+2,limit)
    return tuple(counts[key] for key in ('reference','ordered','peak','extended'))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--last',type=int,default=31)
    p.add_argument('--rebuild-bulk',action='store_true',help='Recompute the earlier weight-zero-through-fourteen table.')
    args=p.parse_args()
    assert 12<=args.first<=args.last<=31
    classify()
    physical_controls()
    word_bank()
    if args.rebuild_bulk:bulk_bounds()
    verify_line_bounds(attach,triple_charge)
    for d in range(args.first,args.last+1):
        print('Difference',d,*check_difference(d),flush=True)
