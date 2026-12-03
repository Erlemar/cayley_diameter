"""Sweep a packet of zeros with an optional initial three-site pass."""
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts, shifted
from wrapped4_residue_lifts import materialize, relative_data
from wrapped4_runs import rectangle


def allocate(p,b,width):
    n=len(p)
    target,sites,_,low=relative_data(p,b)
    high=n-len(sites)-low
    if not sites or min(low,high)<0:
        return None
    gaps=[(sites[(j+1)%len(sites)]-i-1)%n for j,i in enumerate(sites)]
    j=max(range(len(sites)),key=gaps.__getitem__)
    if sum(g//3 for g in gaps)<width//3+(high+2)//3:
        return None
    head={}
    tail={}
    prefix=[]
    if gaps[j]>=width:
        head[j]=width
        cut=(sites[j]+1)%n
    elif width==9:
        pairs=[t for t,g in enumerate(gaps) if g>=3 and gaps[(t+1)%len(sites)]>=6]
        if not pairs:
            return None
        j=pairs[0]
        next_gap=(j+1)%len(sites)
        tail[j]=3
        head[next_gap]=6
        start=(sites[next_gap]-3)%n
        prefix=list(shifted(rectangle(3,1,0),start,n))
        cut=(start+1)%n
    else:
        return None
    lower={i for i in range(n) if target[i]==i}
    groups={}
    for k,(i,g) in enumerate(zip(sites,gaps)):
        for off in range(head.get(k,0),g-tail.get(k,0)-2,3):
            length=min(3,high)
            if length:
                start=(i+1+off)%n
                groups[start]=length
                lower.difference_update((start+t)%n for t in range(length))
                high-=length
    assert high==0 and len(lower)==low
    lift=materialize(target,b,lower)
    code=outgoing_counts(apply_affine(lift,prefix))
    return cut,groups,code,lift,prefix


def sweep(code,groups,cut,width,initial):
    n=len(code)
    assert all(code[(cut+j)%n]==0 for j in range(width))
    blocks=[]
    off=width
    while off<n:
        start=(cut+off)%n
        k=groups.get(start,1)
        assert all(code[(start+i)%n]==code[start] for i in range(k))
        blocks.append((start,k,code[start]))
        off+=k
    assert off==n
    word=[]
    level=0
    maximum=max(code)
    while level<maximum:
        step=initial if level==0 and initial else width
        for start,k,height in reversed(blocks):
            crossed=min(step,max(0,height-level))
            if crossed:
                word.extend(shifted(rectangle(k,crossed,0),start+level,n))
        level+=step
    return word


def wide_word(p,b,width=6):
    if width<3 or width%3 or len(p)<12:
        raise ValueError('The packet uses a positive multiple of three on at least twelve sites.')
    n=len(p)
    choices=[]
    for reflected in (False,True):
        physical=[(-p[-i%n])%n for i in range(n)] if reflected else p
        at=(-b)%n if reflected else b
        data=allocate(physical,at,width)
        if data is None:
            continue
        cut,groups,code,lift,prefix=data
        for initial in range(0,width,3):
            word=prefix+sweep(code,groups,cut,width,initial)
            assert apply_affine(lift,word)==list(range(n))
            if reflected:
                word=[(-1 if m>0 else 1)*(1+(-abs(m)-2)%n) for m in word]
            choices.append((len(word),word))
    return min(choices)[1] if choices else None


def verify():
    rng=Random(211728)
    paths=0
    for n in (36,49,72,95,160):
        for _ in range(22):
            m=rng.randrange(2,max(3,n//7))
            sites=sorted(rng.sample(range(n),m))
            order=rng.sample(sites,m)
            if order==sites:
                order=order[1:]+order[:1]
            b=rng.randrange(2*n//5,3*n//5+1)
            p=[(v+b)%n for v in range(n)]
            for i,v in zip(sites,order):
                p[i]=(v+b)%n
            sizes={}
            for width in (6,9,12):
                word=wide_word(p,b,width)
                if word is None:
                    continue
                assert [v%n for v in apply_affine(p,word)]==list(range(n))
                paths+=1
                sizes[width]=len(word)
            target,marks,_,_=relative_data(p,b)
            q=sum(abs(i-v) for i,v in enumerate(target))-sum(
                v>w for i,v in enumerate(target) for w in target[i+1:])
            if n>=max(6*len(marks)+1,5*len(marks)+12) and min(b,n-b)>q+len(marks):
                assert 3*sizes[6]<=b*(n-b)-q+25*q+14
            if n>=max(6*len(marks)+1,5*len(marks)+18) and min(b,n-b)>q+len(marks):
                assert 3*sizes[9]<=b*(n-b)-q+24*q+20
    print('Replayed',paths,'wide-packet physical words and all candidate affine lifts.')


if __name__=='__main__':
    verify()
