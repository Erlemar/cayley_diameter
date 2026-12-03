"""Check the short-reversal gap reduction and the packet construction for exceptional labels."""
from collections import Counter
from functools import cache
from itertools import accumulate
from random import Random

from verify_reversal_charts import automaton, labels, record_words, restore_short_reversal, width
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_intervals import insert_many
from wrapped4_runs import gather, rectangle
from wrapped4_rotated_scattered_packets import inverted_exchange
from wrapped4_threaded_rectangles import reorder_triples


def check_gap_reductions(rules,prices):
    graph=automaton(rules)
    allowed=[('',0)]
    for word,state in allowed:
        allowed.extend((word+c,dest) for dest,c in graph[state])
    @cache
    def needed(word):
        if 'R' not in word:
            return 0
        best=min(1+needed(word[:i]+'FFF'+word[i+1:])
                 for i,c in enumerate(word) if c=='R')
        for shape in rules:
            for i in range(len(word)-len(shape)+1):
                if word.startswith(shape,i):
                    best=min(best,needed(word[:i]+word[i+len(shape):]))
        return best
    counts=Counter(needed(word) for word,_ in allowed)
    assert counts=={0:3,1:76,2:97,3:46,4:10}
    print('Avoiding gaps by number of clearances:',sorted(counts.items()))
    @cache
    def charge(word):
        if 'R' not in word:
            return 0
        best=min(9+charge(word[:i]+'FFF'+word[i+1:])
                 for i,c in enumerate(word) if c=='R')
        for i in range(len(word)):
            for j in range(i+1,len(word)+1):
                part=word[i:j]
                h=width(part)
                if h%3:
                    continue
                center=(h//6)*3
                if (part,center) in prices and (part,h-center) in prices:
                    fee=max(0,prices[part,center],prices[part,h-center])
                    best=min(best,fee+charge(word[:i]+word[j:]))
        return best
    counts=Counter(charge(word) for word,_ in allowed)
    assert counts=={0:38,3:27,6:46,9:69,12:13,15:21,18:18}
    print('Avoiding gaps by nonnegative charge:',sorted(counts.items()))


def inversions(order):
    return sum(x>y for i,x in enumerate(order) for y in order[i+1:])


def gathering(source,wanted,size):
    lengths={p:len(p) for p in source}
    word=[]
    area=0
    for at,a,b in gather(source,wanted,lengths):
        area+=a*b
        word.extend(shifted(rectangle(a,b,0),at,size))
    return word,area


def grouped_gathering(source,wanted,groups,size):
    """Perform the required exchanges of residual groups through all actual triples."""
    target=wanted+[p for p in source if p not in wanted]
    ranked={}
    at=0
    for p in target:
        ranked[p]=tuple(range(at,at+len(p)))
        at+=len(p)
    packets=[ranked[p] for p in source]
    unplaced=[ranked[p] for p in source if len(p)==1]
    numbered={p:k for k,g in enumerate(groups) for p in g}
    selected=[p for p in wanted if len(p)==1]
    path=[]
    at=0
    while at<len(selected):
        g=groups[numbered[selected[at]]]
        assert selected[at:at+len(g)]==g
        group=[ranked[p] for p in g]
        j=unplaced.index(group[0])
        assert unplaced[j:j+len(g)]==group
        path.extend(inverted_exchange(packets,unplaced[:j],group,0,size))
        del unplaced[j:j+len(g)]
        at+=len(g)
    path.extend(reorder_triples(packets,[ranked[p] for p in target]))
    return path


def sort_with_intervals(z,e,marked,intervals):
    """Insert prepared charts at their gaps, then sort arbitrary feasible residual labels."""
    s=len(z)
    intervals=sorted(intervals)
    assert len({cut for cut,_ in intervals})==len(intervals)
    assert all(0<=cut<s for cut,_ in intervals)
    positive=[i for i,x in enumerate(z) if x>i]
    fixed=[i for i in sorted(marked) if z[i]==i]+[i for i in range(s) if i not in marked]
    assert len(positive)<=e<=len(positive)+len(fixed)
    chosen=set(positive+fixed[:e-len(positive)])
    blocks=dict(intervals)
    n=s+sum(len(t[0]) for _,t in intervals)
    b=e+sum(t[1] for _,t in intervals)
    old=[]
    starts={}
    at=0
    for i in range(s):
        if i in blocks:
            starts[i]=at
            at+=len(blocks[i][0])
        old.append(at)
        at+=1
    assert at==n
    physical=list(range(n))
    for i,v in enumerate(z):
        physical[old[i]]=old[v]
    prep=[]
    post=[]
    packets=[]
    lower=set()
    local_charge=0
    for i in range(s):
        if i in blocks:
            relative,j,p,q=blocks[i]
            h=len(relative)
            at=starts[i]
            physical[at:at+h]=[at+x for x in relative]
            prep.extend(shifted(p,at,n))
            post.extend(shifted(q,at+b,n))
            local_charge+=3*(len(p)+len(q))-j*(h-j)
            for k in range(0,h,3):
                group=tuple(at+(k+t-j)%h for t in range(3))
                assert group==tuple(range(group[0],group[0]+3))
                packets.append(group)
                if k<j:
                    lower.add(group)
        group=(old[z[i]],)
        packets.append(group)
        if i in chosen:
            lower.add(group)
    initial=[(b+v)%n for v in physical]
    high=[p for p in packets if p not in lower]
    p,front_area=gathering(packets,sorted(lower),n)
    q,back_area=gathering(sorted(packets),high,n)
    area=b*(n-b)
    surplus=inversions(z)-2*sum(z[i]-i for i in positive)
    inside=sum(j*(len(u)-j) for _,(u,j,_,_) in intervals)
    assert front_area+back_area==area+surplus-inside
    simple=prep+p+list(shifted(undo(q),b,n))+post
    assert [x%n for x in apply_affine(initial,simple)]==list(range(n))
    assert 3*len(simple)<=area+surplus+local_charge+14*s
    groups=[]
    for i,v in enumerate(z):
        if i==0 or i in marked or i-1 in marked or ((i in chosen)!=(i-1 in chosen)):
            groups.append([])
        groups[-1].append((old[v],))
    assert len(groups)<=2*len(marked)+1
    first=grouped_gathering(packets,sorted(lower),groups,n)
    last=grouped_gathering(sorted(packets),high,groups,n)
    grouped=prep+first+list(shifted(undo(last),b,n))+post
    assert [x%n for x in apply_affine(initial,grouped)]==list(range(n))
    assert 3*len(grouped)<=area+surplus+local_charge+14*len(groups)
    restored=0
    if 2<=b<=n-2 and n>=12:
        for i in range(n):
            if all(initial[(i+k)%n]==(b+i+k)%n for k in range(3)):
                changed=initial.copy()
                j=(i+2)%n
                changed[i],changed[j]=changed[j],changed[i]
                path=restore_short_reversal(n,i,grouped)
                assert len(path)<=len(grouped)+3
                assert [v%n for v in apply_affine(changed,path)]==list(range(n))
                restored+=1
                if restored==3:
                    break
    return len(simple),len(grouped),restored


def labeled_tests(tiles):
    rng=Random(92319)
    simple_moves=grouped_moves=cases=restorations=0
    for _ in range(240):
        s=rng.randrange(4,19)
        z=list(range(s))
        active=[0]+rng.sample(range(1,s),rng.randrange(1,s))
        values=active.copy()
        rng.shuffle(values)
        for i,v in zip(active,values):
            z[i]=v
        pos=sum(v>i for i,v in enumerate(z))
        neg=sum(v<i for i,v in enumerate(z))
        e=rng.randrange(pos,s-neg+1)
        intervals=[]
        for cut in sorted(rng.sample(range(s),rng.randrange(1,min(s,4)+1))):
            shape,tile=rng.choice(tiles)
            if rng.randrange(3)==0:
                inner=rng.choice(tiles)[1]
                gaps=list(accumulate((3 if t=='R' else 1 for t in shape),initial=0))[:-1]
                tile=insert_many(tile,[(rng.choice(gaps),inner)])
            intervals.append((cut,tile))
        a,b,r=sort_with_intervals(z,e,set(active),intervals)
        simple_moves+=a
        grouped_moves+=b
        restorations+=r
        cases+=1
    print('Mixed physical inputs and turns for the two constructions:',cases,simple_moves,grouped_moves)
    print('Physical single-reversal restorations:',restorations)
    total=0
    for _ in range(125):
        shape=''.join(rng.choice('FFR') for _ in range(rng.randrange(7,16)))
        z=labels(shape)
        n=len(z)
        for b in range(n):
            actual=sum(outgoing_counts(minimum_lift([(v+b)%n for v in z])))
            r=shape.count('R')
            assert actual==b*(n-b)+3*r-4*min(b,n-b,r)
            total+=1
    print('Adjacent distances checked:',total)


if __name__=='__main__':
    rules,_,tiles,prices=record_words()
    check_gap_reductions(rules,prices)
    labeled_tests(tiles)
