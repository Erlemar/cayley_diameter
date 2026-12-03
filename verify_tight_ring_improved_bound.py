"""Replay arbitrary mixtures of minimum excursions and the sharper c12 cutoff."""
from argparse import ArgumentParser
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_tight_ring_critical_tiles import CRITICAL, PERIOD, Chart, cyclic, exchange, join, trace
from verify_tight_ring_period_five import relative_order, replay
from verify_tight_ring_small_deficits import (EXCURSIONS, HERE, board, chart_word, cut_order,
                                            physical, through_words)
from wrapped4_general import SHORT_LEFT, shifted
from verify_triple_tiles import turn

MOTIF='41312'
SHORTEST=[[17,17,18,17,19]]+[[-1]*5 for _ in range(4)]
LONGEST=[[-1]*5 for _ in range(3)]+[[21,23,-1,-1,-1],[23,25,22,25,-1],[36,32,24,27,20]]


def strong_bases():
    raw=gzip.decompress((HERE/'tight_ring_cut_six_words.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()=='01303f9cd86639a860f9dc5949d3a6a07c6ea7583084d5dfb45b18437318bfdf'
    result={}
    for line in raw.decode().splitlines():
        h,f,b=line.split('|'); m,c=map(int,h.split())
        assert m in (3,6) and c==6 and m not in result
        order=relative_order(PERIOD,m,c)
        assert order==relative_order(MOTIF,m,1)
        f,b=[list(map(int,s.split())) for s in (f,b)]
        replay(order,f,b)
        result[m]=Chart(10*m,5*m,f,b)
    assert {m:len(v.front)+len(v.back) for m,v in result.items()}=={3:74,6:294}
    return result


def select(word):
    a=len(word)
    pure=[cyclic(word,i-11,12) in CRITICAL for i in range(a)]
    if all(pure):
        first=next(i for i in range(a) if cyclic(word,i,5)==MOTIF)
        return [(first,6)] if a==30 else [],0,0
    result=[];used=set();runs=0
    for i in range(a):
        if not pure[i] or pure[i-1]:continue
        assert all(not pure[(i-j)%a] for j in range(1,12))
        runs+=1
        start=i-11
        number=1
        while pure[(i+number)%a]:number+=1
        phase=next(j for j in range(5) if cyclic(PERIOD,j,11)==cyclic(word,start,11))
        skip=(2-phase)%5
        start+=skip
        available=number+11-skip-2
        for m in [6]*(available//30)+[3]*((available%30)//15):
            assert cyclic(word,start,5*m+2)==MOTIF*m+'41'
            cells={(start+j)%a for j in range(5*m)}
            assert not cells&used
            used.update(cells);result.append((start%a,m));start+=5*m
    return result,a-sum(pure),runs


def bounds():
    offsets=[(2-j)%5+5 for j in range(5)]
    maxima={s:max(L+offsets[j] for j,L in enumerate(row) if L>=0)
            for s,row in enumerate(LONGEST) if any(L>=0 for L in row)}
    assert maxima=={3:29,4:34,5:43}
    assert max(Fraction(r,s) for s,r in maxima.items())==Fraction(29,3)
    assert Fraction(8*6+9,6)<Fraction(29,3)
    coeff=Fraction(78,5)
    rate=max((coeff*r+6)/s for s,r in maxima.items())
    assert (coeff*(8*6+9)+6)/6<rate
    assert rate==Fraction(764,5) and rate-Fraction(3,10)==Fraction(305,2)
    bound=max(Fraction(10,3)*(Fraction(305,2)*d+10-d*d//4) for d in range(615))
    assert bound==77555
    assert Fraction(10,3)*(Fraction(305,2)*609+10-609**2//4)<611
    assert (3*77555+54)//55==4231
    assert 4231**2//4>=290*4231+10
    assert 581**2//4>=145*581+10
    assert 481**2//4>=120*481+25 and 241**2//4>=60*241+10
    return int(bound)


def mixed_controls():
    seeds={}
    wanted=through_words()
    raw=gzip.decompress((HERE/'tight_ring_deficit_three_words.txt.gz').read_bytes())
    for line in raw.decode().splitlines():
        header,*parts=line.split('|')
        if not header.startswith('chart '):continue
        _,w,c=header.split();r,b,p,v=board(w)
        seeds[w]=cut_order(v,int(c)),Chart(len(p),b,*[list(map(int,z.split())) for z in parts])
    assert set(seeds)==set(wanted)
    def check(words):
        first,*rest=words
        order,chart=seeds[first]
        for w in rest:
            o,x=seeds[w];order=order+[len(order)+z for z in o];chart=join(chart,x)
        r,b,p,v=board(''.join(words));n=len(p);seam=(r[-1]+1)%n
        assert chart.lower==b and order==cut_order(v,seam)
        phys=chart_word(seam,chart,n);physical(p,phys)
        a=len(r);s=len(words)
        assert a-b==3*s and 3*len(phys)<=a*b+5*s-8 and len(phys)<=(n*n//4+4)//3
    for pair in product(seeds,repeat=2):check(pair)
    smallest=[w for w in seeds if wanted[w]==0]
    for triple in product(smallest,repeat=3):check(triple)
    return len(seeds)**2+len(smallest)**3


def short_slides(word):
    # Find one free cut, or make one at L,R,L by swapping the first two sites.
    r,b,p,v=board(word);right=set(r);n=len(p);a=len(r);original=p.copy()
    def free():
        return [s for s in range(n) if all((i<s)==(v[i%n]+n*(i//n)<s) for i in range(s-n,s+n))]
    cuts=free();front=[];opened=False
    if not cuts:
        if a>=2*b:return None
        i=next(i for i in range(n) if i not in right and (i+1)%n in right and (i+2)%n not in right)
        j=(i+1)%n
        assert v[i]>i and v[j]<j
        delta=n if j==0 else 0
        v[i],v[j]=v[j]+delta,v[i]-delta
        right.remove(j);right.add(i)
        front.extend(shifted(SHORT_LEFT[1],i,n));cuts=free()
        assert j in cuts;opened=True
    seam=cuts[0]
    u=cut_order(v,seam)
    rr=sorted((i-seam)%n for i in right)
    for i in rr:
        h=i-u[i];assert 0<=h<=2
        if h:
            front.extend(shifted(SHORT_LEFT[h],seam+i-h,n))
            u.insert(i-h,u.pop(i))
    assert u==list(range(n)) and len(front)<=5*a+5*opened
    for g in front:turn(p,g,cyclic=True)
    assert p==[(i+b)%n for i in range(n)]
    # Physical correction of the remaining rotation uses one stable exchange.
    word=front+exchange(a,b,0,n)
    physical(original,word)
    assert 3*len(word)<=a*b+15*a+14+15*opened
    return opened


def controls():
    bases=strong_bases();bound=bounds()
    seeds=list(through_words())
    rng=Random(2806)
    for _ in range(24):
        w=''.join(rng.choice(seeds)+'24131'*rng.randrange(15) for _ in range(rng.randrange(1,4)))
        n,k,l,r,moves=trace(w,bases,select,MOTIF,1,18)
        a=len(w);b=n-a;d=a-b
        assert 3*moves<=a*b-18*k-3*l+15*r+14
        assert Fraction(78,5)*r+6*l<=Fraction(764,5)*d
    sample=next(iter(EXCURSIONS))+'24131'*126
    print('Stronger tile example',trace(sample,bases,select,MOTIF,1,18),flush=True)
    print('All ordered two-seed and three-excursion controls',mixed_controls(),flush=True)
    seen=[0,0]
    for a in range(4,8):
        for d in product(range(6),repeat=a):
            b=sum(x%3 for x in d)
            if b<1 or a+b<9 or not all(d[i-1]%3<=1+x//3<=d[i-1]%3+1+d[i-1]//3 for i,x in enumerate(d)):continue
            if tuple(d)!=min(d[i:]+d[:i] for i in range(a)):continue
            # Exhaust all short necklaces and retain a fixed fraction of the longest controls.
            if a==7 and rng.randrange(25):continue
            result=short_slides(''.join(map(str,d)))
            if result is not None:seen[int(result)]+=1
    assert min(seen)>0
    print('Free and newly opened cut replays',seen,'uniform circumference',bound,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__);ap.add_argument('--lengths',type=Path)
    path=ap.parse_args().lengths
    if path:
        rows=path.read_text().splitlines()
        assert rows==['Shortest '+str(j)+' '+' '.join(map(str,r)) for j,r in enumerate(SHORTEST)]+[
            'Longest '+str(j)+' '+' '.join(map(str,r)) for j,r in enumerate(LONGEST)]
    controls()
