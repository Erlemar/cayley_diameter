"""Certify all positive powers of every legal tight-ring word of primitive length at most six."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_corrected_periods import cap, replay, repeat_order
from verify_tight_ring_critical_tiles import Chart
from verify_tight_ring_ordered_tiles import group_charts
from verify_tight_ring_small_deficits import board, cut_order

HERE=Path(__file__).resolve().parent
LIMIT=45
INF=10**9
WORDS_HASH='6dd57df69d1bb56ecdd76a69fd71344c2956356e63795ba6221f912b11d50d53'


def roots():
    for width in range(1,7):
        for w in product(range(6),repeat=width):
            if any(w[i:]+w[:i]<=w for i in range(1,width)):continue
            if not any(d%3 for d in w):continue
            if all(w[i-1]%3<=1+w[i]//3<=w[i-1]%3+1+w[i-1]//3 for i in range(width)):
                yield ''.join(map(str,w))


def free_seams(word):
    a=len(word)
    b=sum(int(x)%3 for x in word)
    n=a+b
    # Four copies give nonempty ordered classes even for the smallest digits.
    # The relative lift repeats every n sites, independently of the number of copies.
    _,_,_,v=board(word*max(4,(12+n-1)//n))
    assert all(y+n==v[i+n] for i,y in enumerate(v[:-n]))
    v=v[:n]
    assert sum(v)==n*(n-1)//2
    result={}
    for s in range(n):
        order=tuple(v[j%n]+n*(j//n)-s for j in range(s,s+n))
        if sorted(order)==list(range(n)):result[s]=order
    return result


def earlier(a,b,k):
    n=k*(a+b)
    return n<=29 or (22*min(a,b)<=17*max(a,b) and (n>=61 or n in (50,55,56,57,59)))


def joined_prices(a,b,seeds,limit):
    costs=[0]
    for k in range(1,limit+1):
        cost=seeds.get(k,INF)
        if k*(a+b)>=6:
            for j in range(1,k//2+1):
                if costs[j]+costs[k-j]>=cost:continue
                other=k-j
                candidate=(costs[j]+costs[other]+rectangle_cost(j*a,other*b)
                           +rectangle_cost(other*a,j*b))
                cost=min(cost,candidate)
        costs.append(cost)
    return costs


def growth(a,b,t,price,start):
    if (t*a)%3 or (t*b)%3:return False
    error=3*price-t*t*a*b
    if a==b:return error<=0
    return (a-b)**2*(2*t*start+t*t)//4-2>=error


def joined_control(w,seam,seam_order,records,prices,start,step):
    """Construct and physically replay the first induction step at the certified seam."""
    a=len(w)
    b=sum(int(x)%3 for x in w)
    n=a+b
    cache={}
    def chart(k):
        if k in cache:return cache[k]
        if (seam,k) in records:
            f,g=records[seam,k]
            if len(f)+len(g)==prices[k]:
                cache[k]=Chart(n*k,b*k,list(f),list(g))
                return cache[k]
        for j in range(1,k//2+1):
            v=k-j
            if prices[j]+prices[v]+rectangle_cost(j*a,v*b)+rectangle_cost(v*a,j*b)==prices[k]:
                cache[k]=group_charts([chart(j),chart(v)],k*n)
                return cache[k]
        raise AssertionError((w,seam,k,prices[k]))
    k=start+step
    result=group_charts([chart(start),chart(step)],k*n)
    actual=cut_order(board(w*k)[3],seam)
    assert tuple(actual)==repeat_order(seam_order,k)
    turns=len(result.front)+len(result.back)
    assert turns<=cap(k*n)
    replay(actual,result)
    return turns


def verify_certificate(bank,plans,controls):
    total=Counter()
    check_count=literal=control_words=control_turns=0
    words=list(roots())
    assert Counter(map(len,words))=={1:3,2:8,3:30,4:103,5:394,6:1483}
    assert set(bank)<=plans.keys()<=set(words)
    for w in words:
        a=len(w)
        b=sum(int(c)%3 for c in w)
        n=a+b
        seams=free_seams(w)
        h=sum(1+int(c)//3 for c in w)
        if not seams:reason='no free cut'
        elif h==max(a,b):reason='minimum crossings'
        elif a==b==5:reason='balanced five'
        elif w=='1123':
            left=free_seams('1114')[3]
            assert tuple(left.index(j) for j in range(8))==seams[5] and a==b==4
            reason='inverse half-turn'
        else:reason='certified'
        total[reason]+=1
        if reason!='certified':
            assert w not in plans
            continue
        stop,root,t=plans[w]
        assert 1<=stop<=LIMIT+1
        seeds=defaultdict(dict)
        for (s,k),(f,hword) in bank.get(w,{}).items():
            assert s in seams and 1<=k<=LIMIT
            chart=Chart(k*n,k*b,list(f),list(hword))
            replay(repeat_order(seams[s],k),chart)
            seeds[s][k]=len(f)+len(hword)
            literal+=len(f)+len(hword)
        limit=max(stop+t-1,t)
        price={s:joined_prices(a,b,table,limit) for s,table in seeds.items()}
        for k in range(1,stop):
            check_count+=1
            assert earlier(a,b,k) or any(c[k]<=cap(k*n) for c in price.values()),(w,k)
        if t:
            assert root in price and stop+t-1<=LIMIT
            c=price[root]
            assert growth(a,b,t,c[t],stop) and all(c[k]<=cap(k*n) for k in range(stop,stop+t))
            check_count+=t
            if controls:
                control_turns+=joined_control(w,root,seams[root],bank[w],c,stop,t)
                control_words+=1
        else:
            assert root==-1 and 22*min(a,b)<=17*max(a,b) and n*stop>=61
    assert total=={'no free cut':92,'minimum crossings':44,'balanced five':94,
                   'inverse half-turn':1,'certified':1790}
    assert len(plans)==1790 and (check_count,literal)==(4967,41013)
    if controls:
        assert control_words==1789
        print('Constructed induction steps',control_words,'physical turns',control_turns)
    return total,check_count,literal


def verify(controls=False):
    raw=decompress((HERE/'tight_ring_short_period_words.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()==WORDS_HASH
    plans={}
    bank=defaultdict(dict)
    for row in raw.decode('ascii').splitlines():
        head,*parts=row.split('|')
        mode,w,*args=head.split()
        if mode=='P':
            assert w not in plans and not parts and len(args)==3
            plans[w]=tuple(map(int,args))
        else:
            assert mode=='L' and len(args)==2 and len(parts)==2
            s,k=map(int,args)
            assert (s,k) not in bank[w]
            bank[w][s,k]=tuple(tuple(map(int,v.split())) for v in parts)
    assert sum(map(len,bank.values()))==2135
    result=verify_certificate(bank,plans,controls)
    print('Legal primitive roots with a nonempty left population by length',dict(sorted(Counter(map(len,roots())).items())))
    print('Proof classes',dict(result[0]),'integer checks',result[1])
    print('Ordinary charts',sum(map(len,bank.values())),'physical turns',result[2])
    print('Uncompressed certificate SHA-256',sha256(raw).hexdigest())


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--joined-controls',action='store_true',help='build and replay one full induction step per growing family')
    verify(parser.parse_args().joined_controls)
