"""Sorting doubled chord matchings by assigning the fixed pairs to two bands."""
from random import Random

from wrapped4_paired_blocks import doubled, invert_word, replay, shift_word
from wrapped4_runs import rectangle


def balance_certificate():
    """Worst number of deficient singleton choices in a strip of half-width four."""
    states={(0,99,99,99,99)}
    seen={}
    maxima=(2,1,1,2,2)
    for j in range(30):
        key=j%6,frozenset(states)
        if key in seen:
            assert (seen[key],j)==(3,9)
            return len(states)
        seen[key]=j
        for row in states:
            for d in range(j%2,min(4,j)+1,2):
                assert row[d]<=maxima[d]
        following=set()
        for row in states:
            for common in range(3):
                cost=[99]*5
                for d in range(j%2,5,2):
                    a=(common+(j+d)//2)%3
                    c=(common+(j-d)//2)%3
                    if d<4:
                        cost[d+1]=min(cost[d+1],row[d]+(a<c))
                    if d:
                        cost[d-1]=min(cost[d-1],row[d]+(c<a))
                following.add(tuple(cost))
        states=following
    raise AssertionError('The certified period did not close.')


def pair_allocation(t,u):
    """Minimize the actual singleton and contiguous fixed-group residue cost."""
    positive=[]
    fixed=0
    paths=[(0,())]
    i=0
    while i<len(t):
        if t[i]!=i:
            if i<t[i]:
                crossing=sum(i<t[j]<t[i] for j in positive)
                common=len(positive)-crossing
                paths=[(v+(common+h)%3+(common+fixed-h)%3,z)
                       for h,(v,z) in enumerate(paths)]
                positive.append(i)
            i+=1
            continue
        g=1
        while i+g<len(t) and t[i+g]==i+g:
            g+=1
        new=[None]*(fixed+g+1)
        for h,(cost,chosen) in enumerate(paths):
            a=len(positive)+h
            c=len(positive)+fixed-h
            for l in range(g+1):
                r=g-l
                first=(l*c)%3+(r*(a+l))%3
                last=(r*a)%3+(l*(c+r))%3
                start=i if first<=last else i+r
                candidate=cost+min(first,last)
                if new[h+l] is None or candidate<new[h+l][0]:
                    new[h+l]=candidate,chosen+tuple(range(start,start+l))
        paths=new
        fixed+=g
        i+=g
    if not len(positive)<=u<=len(positive)+fixed:
        raise ValueError('The specified offset is outside the two band quotas.')
    return set(positive).union(paths[u-len(positive)][1])


def gather_pairs(source,wanted):
    """Gather an ordered block, or three adjacent pairs in reverse order."""
    active=list(source)
    best={0:(0,())}
    for i,first in enumerate(wanted):
        past,plan=best[i]
        j=active.index(first)
        length=1
        while i+length<len(wanted) and j+length<len(active) and active[j+length]==wanted[i+length]:
            length+=1
        options=[(k,j,0) for k in range(1,length+1)]
        if i+3<=len(wanted) and j>=2 and list(wanted[i:i+3])==active[j-2:j+1][::-1]:
            options.append((3,j-2,3))
        if i+2<=len(wanted) and j>=1 and (j-1)%3==1 and wanted[i+1]==active[j-1]:
            options.append((2,j-1,2))
        for k,before,reverse in options:
            extra=2*(k*before%3)
            cost=past+((4*(2*before+1))//3 if reverse==2
                       else (4*k*before+extra)//3+4*(reverse==3))
            if i+k not in best or cost<best[i+k][0]:
                best[i+k]=(cost,plan+((i,before,k,reverse),))
        active.pop(j)
    moves=[]
    count,plan=best[len(wanted)]
    for i,before,k,reverse in plan:
        if reverse==2:
            if before>1:
                moves.extend(rectangle(2*(before-1),4,2*(i+1)))
            moves.extend((1 if z>0 else -1)*(2*i+abs(z)) for z in (2,-1,-3,2))
            continue
        if reverse==3:
            moves.extend((1 if z>0 else -1)*(2*(i+before)+abs(z)) for z in (2,-1,-3,2))
        if before:
            moves.extend(rectangle(2*before,2*k,2*i))
    assert len(moves)==count
    return moves


def word(t,u,all_seams=True,try_reflection=True):
    m=len(t)
    if m<6 or sorted(t)!=list(range(m)) or any(t[t[i]]!=i for i in range(m)):
        raise ValueError('Supply a coarse involution on at least six sites.')
    n=2*m
    best=None
    for seam in range(m if all_seams else 1):
        local=[(t[(i+seam)%m]-seam)%m for i in range(m)]
        chosen=pair_allocation(local,u)
        first=gather_pairs(local,sorted(local[i] for i in chosen))
        last=gather_pairs(range(m),[v for i,v in enumerate(local) if i not in chosen])
        path=shift_word(first,2*seam,n)+shift_word(invert_word(last),2*(seam+u),n)
        if best is None or len(path)<len(best):
            best=path
        if len(best)<=(m*m+4)//3:
            break
    if all_seams and try_reflection and 2*u==m and len(best)>(m*m+4)//3:
        mirror=[m-1-z for z in t[::-1]]
        other=word(mirror,u,True,False)
        if len(other)<len(best):
            best=[(-1 if z>0 else 1)*(1+(-3-abs(z))%n) for z in other]
    return best


def verify():
    balance_certificate()
    for a in range(3):
        for c in range(3):
            v=lambda x,y:-((-x*y)%3)
            assert c-(v(a+1,c)-v(a,c))==3*(a<c)
            assert a-(v(a,c+1)-v(a,c))==3*(c<a)
    rng=Random(37319)
    verified=0
    for m in range(6,39):
        for _ in range(32):
            t=list(range(m))
            k=rng.randrange(m//2+1)
            points=rng.sample(t,2*k)
            for a,b in zip(points[::2],points[1::2]):
                t[a],t[b]=b,a
            u=rng.choice((m//2,(m+1)//2,rng.randrange(k,m-k+1)))
            path=word(t,u)
            source=[(v+2*u)%(2*m) for v in doubled(t)]
            assert replay(source,path,True)==list(range(2*m))
            assert len(path)<=(m*m+4)//3
            verified+=1
    for diagram in ('(.())((.()))(.())((.()))','(.())((.()))((.()))(.())'):
        t=list(range(len(diagram)))
        opens=[]
        for i,v in enumerate(diagram):
            if v=='(':
                opens.append(i)
            if v==')':
                j=opens.pop()
                t[i],t[j]=j,i
        m=len(t)
        path=word(t,m//2)
        assert len(path)<=(m*m+4)//3
        assert replay([(v+m)%(2*m) for v in doubled(t)],path,True)==list(range(2*m))
    print('Verified the assignment automaton and',verified+2,'physical sorting words.')


if __name__=='__main__':
    verify()
