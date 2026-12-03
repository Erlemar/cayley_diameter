"""Construct wrapped four-turn words when every moving interval has width divisible by three."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial
from random import Random

from verify_five_run_steps import replay
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import gather, rectangle


def sort_at_width(board,b,seam=0,join_last_pair=False,larger_first=False):
    n=len(board)
    sigma=[(board[(i+seam)%n]-seam-b)%n for i in range(n)]
    fixed=[i for i,v in enumerate(sigma) if i==v]
    positive=sum(i<v for i,v in enumerate(sigma))
    h=b-positive
    if not 0<=h<=len(fixed):raise ValueError('Width outside the ordinary interval.')
    other=len(fixed)-h
    u,v=h%3,other%3
    # First the complete triples of each color in fixed-site order. Of the
    # two remainders, put the smaller one last, breaking ties arbitrarily.
    colors=[True]*(h-u)+[False]*(other-v)
    last_red=u<=v and not (larger_first and u==v==1 and h>other)
    colors+=([False]*v+[True]*u) if last_red else ([True]*u+[False]*v)
    tied={i for i,take in zip(fixed,colors) if take}
    lengths={};front_order=[];back_order=[]
    i=0
    while i<n:
        j=i+1
        if sigma[i]!=i:
            while j<n and sigma[j]==sigma[i]+j-i:j+=1
            if (j-i)%3:raise ValueError('Cut splits a moving triple or interval width is not divisible by three.')
        elif join_last_pair and i==n-2:
            assert sigma[i+1]==i+1 and (i in tied)==(i+1 in tied)
            j=i+2
        lengths[sigma[i]]=j-i
        (front_order if sigma[i]>i or i in tied else back_order).append(sigma[i])
        i=j
    front=gather(list(lengths),sorted(front_order),lengths)
    rear=gather(sorted(lengths),back_order,lengths)
    area=sum(a*c for _,a,c in front+rear)
    first=[z for s,a,c in front for z in rectangle(a,c,s)]
    last=[z for s,a,c in rear for z in rectangle(a,c,s)]
    word=[*shifted(first,seam,n),*shifted(undo(last),seam+b,n)]
    cap=0 if not u*v else 14 if u==v==1 else 20 if u==v==2 else 10
    assert 3*len(word)-area<=cap
    return word,area,cap


def strict_ordinary(board,b,seam):
    """Use one final pair or the larger opposite quota at compressed defect one."""
    n=len(board)
    area=sum(outgoing_counts(minimum_lift(board)))
    q=b*(n-b)-area
    if q==0:
        from wrapped4_rotation_words import rotation_word
        assert all(v==(i+b)%n for i,v in enumerate(board))
        word=rotation_word(n,b)
    else:
        join_pair=q==9 and b%3==(n-b)%3==2
        if join_pair:
            fixed=[(v-i)%n==b for i,v in enumerate(board)]
            seam=next(i for i in range(n) if fixed[i-2] and fixed[i-1] and not fixed[i])
        word,_,_=sort_at_width(board,b,seam,join_pair,True)
        if q==9:assert 3*len(word)<=b*(n-b)+1
    if n%6 in (1,5):assert len(word)<=n*n//4//3
    return word


def sort_outer(sigma,h,slots):
    """Sort an aligned outer offset by descending adjacent affine block exchanges."""
    n=len(sigma)
    residual=[(v+h-i)%n for i,v in enumerate(sigma)]
    to_lower=sum(residual)//n
    spans={i:3 for i in slots if sigma[i]!=i}
    spans.update((i,1) for i,v in enumerate(sigma) if i==v)
    assert sum(spans.values())==n
    lifted=[i+r for i,r in enumerate(residual)]
    for i,w in sorted(spans.items(),key=lambda pair:-residual[pair[0]]):
        if to_lower==0:break
        if w>to_lower:raise ValueError('The minimum lift needs a split triple.')
        assert len(set(residual[i:i+w]))==1
        for j in range(i,i+w):lifted[j]-=n
        to_lower-=w
    assert to_lower==0 and len({lifted[i]-i for i,v in enumerate(sigma) if i==v})<=1
    area=sum(outgoing_counts(lifted))
    def at(i):
        period,j=divmod(i,n)
        return lifted[j]+period*n
    word=[]
    while True:
        start=next((i for i,w in spans.items() if at(i)>at(i+w)),None)
        if start is None:break
        a=spans.pop(start);b=spans.pop((start+a)%n)
        assert (a==3 or b==3) and at(start)>at(start+a+b-1)
        block=[at(j) for j in range(start+a,start+a+b)]+[at(j) for j in range(start,start+a)]
        for i,value in enumerate(block,start):
            period,j=divmod(i,n);lifted[j]=value-period*n
        spans[start]=b;spans[(start+b)%n]=a
        word.extend(shifted(rectangle(a,b,0),start,n))
    assert lifted==list(range(n)) and 3*len(word)==area
    return word,area


def sort_common_displacement(board,h):
    """Price arbitrary offsets with one exceptional circular displacement class."""
    n=len(board)
    lift=minimum_lift(board)
    b=max(v-i for i,v in enumerate(lift))
    residues=[(v-i)%n for i,v in enumerate(board)]
    if all(r==residues[0] for r in residues):
        from wrapped4_rotation_words import rotation_word
        return rotation_word(n,residues[0]),sum(outgoing_counts(lift)),None
    seam=next(i for i in range(n) if residues[i-1]==b and residues[i]!=b)
    if b==h:return sort_at_width(board,b,seam)
    sigma=[(board[(i+seam)%n]-seam-b)%n for i in range(n)]
    fixed=[i for i,v in enumerate(sigma) if i==v]
    quota=b-sum(i<v for i,v in enumerate(sigma))
    c=quota%3
    if c==0 and quota==len(fixed):c=3
    assert fixed[-3:]==list(range(n-3,n)) and 0<=quota-c<=len(fixed)-3
    tied=set(fixed[:quota-c])
    regular=[]
    i=0
    while i<n-3:
        if residues[(i+seam)%n]==h:w=1
        else:
            w=3
            assert i+w<=n-3 and sigma[i:i+w]==list(range(sigma[i],sigma[i]+w))
        regular.append((sigma[i],w,sigma[i]>i or i in tied))
        i+=w
    def price(pieces):
        lengths={s:w for s,w,_ in pieces}
        front=gather(list(lengths),sorted(s for s,w,selected in pieces if selected),lengths)
        back=gather(sorted(lengths),[s for s,w,selected in pieces if not selected],lengths)
        area=sum(w*d for _,d,w in front+back)
        first=[z for s,d,w in front for z in rectangle(d,w,s)]
        last=[z for s,d,w in back for z in rectangle(d,w,s)]
        return [*shifted(first,seam,n),*shifted(undo(last),seam+b,n)],area
    options=[]
    for groups in (((True,c),(False,3-c)),((False,3-c),(True,c))):
        pieces=regular.copy();i=n-3
        for selected,w in groups:
            if w:pieces.append((i,w,selected));i+=w
        options.append(price(pieces))
    word,area=min(options,key=lambda x:len(x[0]))
    assert area==sum(outgoing_counts(lift))
    excess=3*len(word)-area
    if c in (0,3):assert excess==0
    assert excess<=24
    if min(b,n-b)>=4:
        assert excess<=12
        if excess>10:assert excess==12 and (b*(n-b)-area)%3==2
    if n>=21 and b*(n-b)-area>=6:assert len(word)<=(n*n//4+4)//3
    return word,area,excess


def check_strict_exterior_cores():
    """Enumerate the small moving supports left by the split-donor charge."""
    def layouts(k,t):
        for selected in combinations(range(k+t),k):
            triples=[];singles=[];i=0
            for block in range(k+t):
                if block in selected:
                    triples.append(i);i+=3
                else:
                    singles.append(i);i+=1
            yield triples,singles

    for residue,defects in [(1,(1,4,7)),(2,(1,3))]:
        counts=Counter()
        for q in defects:
            for k in range(2*q//5+1):
                for t in range(residue,2*q-5*k+1,3):
                    m=3*k+t
                    placements=list(layouts(k,t))
                    for source,sites in placements:
                        for target,images in placements:
                            for order in permutations(target):
                                p=[-1]*m
                                for i,j in zip(source,order):
                                    p[i:i+3]=range(j,j+3)
                                for shift in range(t):
                                    for i,j in zip(sites,images[shift:]+images[:shift]):p[i]=j
                                    if any(i==j for i,j in enumerate(p)):continue
                                    if len({((p[i]-i)%m)%3 for i in sites})!=1:continue
                                    defect=sum(abs(i-j) for i,j in enumerate(p))-sum(
                                        j>v for i,j in enumerate(p) for v in p[i+1:])
                                    if defect!=q:continue
                                    counts[k,t,q]+=1
                                    assert any(p[i] in sites and p[p[i]]==i for i in sites)
        expected={(0,4,4):1,(1,4,7):8} if residue==1 else {(0,2,1):1}
        assert counts==expected
        print('Exterior cores at circumference residue',residue,'before the odd-cycle exclusion',
              dict(counts),flush=True)


def outer_controls():
    rng=Random(735);count=turns=0;sizes=set();overall=other=split=all_turns=0;outside=Counter()
    for trial in range(160):
        k=rng.randrange(3,14);order=list(range(k));rng.shuffle(order)
        gaps=[rng.randrange(5) for _ in order]
        if trial%2==0:gaps[-1]+=(-sum(gaps))%3
        slots=[];sigma=[]
        for gap in gaps:
            slots.append(len(sigma));sigma.extend((0,0,0))
            sigma.extend(range(len(sigma),len(sigma)+gap))
        for i,j in enumerate(order):sigma[slots[i]:slots[i]+3]=range(slots[j],slots[j]+3)
        n=len(sigma);p=sum(i<v for i,v in enumerate(sigma));f=sum(i==v for i,v in enumerate(sigma))
        for h in range(n):
            board=[(v+h)%n for v in sigma]
            full,area,excess=sort_common_displacement(board,h)
            replay(board,full);overall+=1;all_turns+=len(full)
            if h<p or h>p+f:
                other+=1;split+=bool(excess)
                if excess is not None:outside[excess]+=1
                if n%6 in (1,5) and n>=11:
                    b=max(v-i for i,v in enumerate(minimum_lift(board)))
                    if b==h:
                        full=strict_ordinary(board,b,0)
                        replay(board,full)
                    assert len(full)<=n*n//4//3
            if not ((h<p and h%3==0) or (h>p+f and (n-h)%3==0)):continue
            word,area=sort_outer(sigma,h,slots)
            assert area==sum(outgoing_counts(minimum_lift(board)))
            replay(board,word);count+=1;turns+=len(word);sizes.add(n%3)
    assert sizes=={0,1,2}
    print('Outer offsets with exact shortest words',count,'turns',turns,flush=True)
    assert split and other>count
    print('All offsets',overall,'word turns',all_turns,'exterior',other,'with positive excess',split,
          'exterior excess histogram',dict(sorted(outside.items())),flush=True)


def verify():
    rng=Random(734);counts=Counter();turns=0;large_runs=0;strict_count=strict_turns=0
    def test(order,gaps):
        nonlocal turns,large_runs,strict_count,strict_turns
        starts=[];sigma=[]
        for gap in gaps:
            starts.append(len(sigma));sigma.extend((0,0,0))
            sigma.extend(range(len(sigma),len(sigma)+gap))
        for i,j in enumerate(order):sigma[starts[i]:starts[i]+3]=range(starts[j],starts[j]+3)
        n=len(sigma);fixed=sum(i==v for i,v in enumerate(sigma));positive=sum(i<v for i,v in enumerate(sigma))
        q0=sum(abs(i-j) for i,j in enumerate(order))-sum(x>y for i,x in enumerate(order) for y in order[i+1:])
        choices=range(fixed+1) if len(order)<=3 else sorted({0,fixed,*[rng.randrange(fixed+1) for _ in range(4)]})
        for quota in choices:
            b=positive+quota
            if b>=n:continue
            origin=rng.randrange(n)
            p=[(sigma[(i-origin)%n]+origin+b)%n for i in range(n)]
            word,area,cap=sort_at_width(p,b,origin)
            assert area==b*(n-b)-9*q0==sum(outgoing_counts(minimum_lift(p)))
            replay(p,word)
            if n%6 in (1,5):
                strict=strict_ordinary(p,b,origin);replay(p,strict)
                strict_count+=1;strict_turns+=len(strict)
            counts[cap]+=1;turns+=len(word)
            large_runs=max(large_runs,sum(p[(i+1)%n]!=(v+1)%n for i,v in enumerate(p)))
            if q0>=2:assert len(word)<=(n*n//4+4)//3
    for k in (2,3):
        for p in permutations(range(k)):
            for gaps in product(range(4),repeat=k):
                if 3*k+sum(gaps)>=12:test(p,gaps)
    for _ in range(180):
        k=rng.randint(3,14);p=list(range(k));rng.shuffle(p)
        gaps=[rng.randrange(6) for _ in p]
        if 3*k+sum(gaps)>=12:test(p,gaps)
    assert set(counts)=={0,10,14,20} and large_runs>20
    print('Physical words by excess ceiling',dict(sorted(counts.items())),'turns',turns,
          'largest run count',large_runs,flush=True)
    print('Odd sizes coprime to three, strict ordinary words',strict_count,'turns',strict_turns,flush=True)


def family_size(n):
    def derangements(k):
        return sum((-1)**j*(factorial(k)//factorial(j)) for j in range(k+1))
    one=1
    for k in range(1,(n-1)//3+1):
        ways,remainder=divmod(n*comb(n-2*k-1,k-1),k)
        assert not remainder
        one+=ways*derangements(k)
    if n%3:return one,n*one
    k=n//3
    one+=3*derangements(k)-2*(k-1)
    return one,n*one-(k-1)*(9*factorial(k)-6*k)


def count_controls():
    for n in (7,8,9):
        count=prescribed=0
        for p in permutations(range(n)):
            delta=[(v-i)%n for i,v in enumerate(p)]
            starts=[i for i in range(n) if delta[i]!=delta[i-1]]
            if not starts:
                count+=1;prescribed+=delta[0]==0 or (n%3==0 and delta[0]%3==0);continue
            bad={delta[i] for i,j in zip(starts,starts[1:]+[n+starts[0]]) if (j-i)%3}
            count+=len(bad)<=1
            prescribed+=bad=={0} or (not bad and delta[0]%3==0)
        assert family_size(n)==(prescribed,count)
    assert family_size(21)==(108136,1998948)
    assert family_size(33)==(3370263017,107626168221)
    print('Prescribed and arbitrary offsets at 21 and 33',family_size(21),family_size(33),flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
    check_strict_exterior_cores()
    outer_controls()
    count_controls()
