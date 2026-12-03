"""Find admissible insertion cuts from monotone trajectories in a physical word."""
from itertools import accumulate
from random import Random

from wrapped4_general import outgoing_counts
from wrapped4_growth import all_cut_bounds, envelope, inflate_word
from wrapped4_paired_blocks import replay
from wrapped4_rotation_words import rotation_word


def travel(n,word):
    labels=list(range(n))
    right=[0]*n
    left=[0]*n
    for move in word:
        start=abs(move)-1
        sites=[(start+j)%n for j in range(4)]
        old=[labels[i] for i in sites]
        if move>0:
            right[old[0]]+=3
            for j in old[1:]:
                left[j]+=1
            new=old[1:]+old[:1]
        else:
            left[old[-1]]+=3
            for j in old[:-1]:
                right[j]+=1
            new=old[-1:]+old[:-1]
        for i,v in zip(sites,new):
            labels[i]=v
    return right,left


def defect(t):
    sites=[i for i,v in enumerate(t) if i!=v]
    ranks={v:i for i,v in enumerate(sites)}
    p=[ranks[t[i]] for i in sites]
    return sum(abs(v-i) for i,v in enumerate(p))-sum(v>w for i,v in enumerate(p) for w in p[i+1:])


def size_test(a,b,m,q,length):
    """Sufficient finite inequalities for the bound on nonmonotone fixed labels."""
    n=a+b
    slack=3*length-a*b+q
    small=min(a,b)
    max_extra=(3*length-small)//n
    return (slack>=0 and small>=m+slack//2+1 and small>slack-q
            and small-1-max_extra>=m and 2*small-1-max_extra>slack)


def carriers(t,b,word):
    """Right and left cuts in each marked gap, with observed sorting directions."""
    n=len(t)
    right,left=travel(n,word)
    sites=[i for i,v in enumerate(t) if i!=v]
    if not sites:
        raise ValueError('The pure rotation needs no marked-gap reduction.')
    bounds=all_cut_bounds(envelope(n,word))
    directions=[]
    misses=0
    for i,j in zip(sites,sites[1:]+sites[:1]):
        cuts=[[],[]]
        for step in range(1,(j-i)%n):
            k=(i+step)%n
            if left[k]==0 and right[k]==b:
                cut=(k+1)%n
                assert bounds[cut][1]<=cut+b
                cuts[0].append(cut)
            elif right[k]==0 and left[k]==n-b:
                assert bounds[k][0]>=k+b-n
                cuts[1].append(k)
            else:
                misses+=1
        directions.append(cuts)
    assert all((i+r-l)%n==(v+b)%n for i,(v,r,l) in enumerate(zip(t,right,left)))
    q=defect(t)
    if size_test(n-b,b,len(sites),q,len(word)):
        assert misses<=3*len(word)-b*(n-b)+q
        assert sum(len(c[0]) for c in directions)<=n-b
        assert sum(len(c[1]) for c in directions)<=b
    return directions,misses


def grow_with_quotas(t,b,word,counts,right_quota):
    """Insert the given triples using exactly right_quota right-moving packets."""
    directions,_=carriers(t,b,word)
    if len(counts)!=len(directions) or any(v<0 for v in counts) or not 0<=right_quota<=sum(counts):
        raise ValueError('Use nonnegative gap counts and a quota within their total.')
    assigned=[v if R and not L else 0 for v,(R,L) in zip(counts,directions)]
    if any(v and not (R or L) for v,(R,L) in zip(counts,directions)):
        return None
    need=right_quota-sum(assigned)
    if need<0:
        return None
    for i,(R,L) in enumerate(directions):
        if R and L:
            assigned[i]=min(counts[i],need)
            need-=assigned[i]
    if need:
        return None
    packets=[]
    for v,r,(R,L) in zip(counts,assigned,directions):
        if r:
            packets.extend([(R[0],1)]*r)
        if v>r:
            packets.extend([(L[0],-1)]*(v-r))
    n=len(t)
    copies=[0]*n
    for cut,_ in packets:
        copies[cut]+=3
    old=[i+j for i,j in enumerate(accumulate(copies))]
    new=list(range(n+3*len(packets)))
    for i,j in enumerate(t):
        new[old[i]]=old[j]
    left_quota=sum(counts)-right_quota
    new_b=b+3*left_quota
    path=inflate_word(n,b,word,packets)
    assert len(path)==len(word)+b*right_quota+(n-b)*left_quota+3*left_quota*right_quota
    return new,new_b,path


def balanced_growth(t,b,word,counts):
    """Insert a prescribed number of triples in each gap, balancing the two widths."""
    if sum(counts)%2:
        raise ValueError('Balanced insertion needs an even number of triples.')
    return grow_with_quotas(t,b,word,counts,sum(counts)//2)


def majority_test(gaps,weights,a,b,q,cap):
    """Test the least number of fixed sites held by a strict majority of the packets."""
    total=sum(weights)
    slack=3*cap-a*b+q
    if not total or total%2 or not size_test(a,b,len(gaps),q,cap):
        return False
    if any(w and g<=slack for w,g in zip(weights,gaps)):
        return False
    cost={0:0}
    for w,g in zip(weights,gaps):
        if w:
            for old,x in tuple(cost.items()):
                cost[old+w]=min(cost.get(old+w,sum(gaps)+1),x+g)
    return min(x for w,x in cost.items() if 2*w>total)>max(a,b)+slack


def verify():
    from wrapped4_four_mark import four_mark_word
    rng=Random(821920)
    # Deleting a fixed rank from an arbitrary lift preserves every other pair.
    for n in range(6,24):
        for _ in range(24):
            j=rng.randrange(n)
            sites=[i for i in range(n) if i!=j]
            t=list(range(n))
            for i,v in zip(sites,rng.sample(sites,len(sites))):
                t[i]=v
            b=rng.randrange(n)
            x=[rng.randrange(-2,4) for i in t]
            x[(j+1)%n]+=b-sum(x)
            w=[b+v-n*z for v,z in zip(t,x)]
            rank=[v-(v>j) for i,v in enumerate(t) if i!=j]
            widths=b-x[j]
            y=[widths+v-(n-1)*z for v,z in zip(rank,x[:j]+x[j+1:])]
            out=outgoing_counts(w)
            incoming=out[j]-w[j]+j
            assert sum(out)-sum(outgoing_counts(y))==out[j]+incoming
    cases=grown=guaranteed=0
    for n in (32,39,56,65,84):
        for trial in range(4):
            m=2+trial%3
            b=n//2+trial%2
            sites=sorted(rng.sample(range(n),m))
            t=list(range(n))
            for i,v in zip(sites,sites[1:]+sites[:1]):
                t[i]=v
            p=[(v+b)%n for v in t]
            root=four_mark_word(p,b)
            for word in (root,[2,-2]+root):
                directions,_=carriers(t,b,word)
                cases+=1
                if size_test(n-b,b,m,defect(t),len(word)):
                    guaranteed+=1
                right=next((i for i,(r,l) in enumerate(directions) if r),None)
                left=next((i for i,(r,l) in enumerate(directions) if l),None)
                if left is None or right is None:
                    continue
                counts=[0]*m
                counts[right]+=1
                counts[left]+=1
                larger,at,path=balanced_growth(t,b,word,counts)
                physical=[(v+at)%len(larger) for v in larger]
                assert replay(physical,path,True)==list(range(len(larger)))
                gaps=[(j-i-1)%n for i,j in zip(sites,sites[1:]+sites[:1])]
                for j in range(m):
                    values=[2*int(i==j) for i in range(m)]
                    if majority_test(gaps,values,n-b,b,defect(t),len(word)):
                        assert all(directions[j])
                grown+=1
    assert confirmed_rotation_travel(121)
    print('Verified 432 fixed-row deletions,',cases,'sorting words,',guaranteed,
          'size-qualified carrier bounds and',grown,'balanced physical enlargements.')


def confirmed_rotation_travel(n):
    b=n//2
    right,left=travel(n,rotation_word(n,b))
    return all((i+r-l)%n==(i+b)%n for i,(r,l) in enumerate(zip(right,left)))


if __name__=='__main__':
    verify()
