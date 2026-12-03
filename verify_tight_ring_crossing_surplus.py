"""Project an ordered relative lift onto elementary intervals and price its crossing surplus."""
from collections import deque
from functools import cache
from itertools import permutations, product
from pathlib import Path
from random import Random

from verify_mixed_short_reversals import restore_adjacent
from verify_tight_ring_ordered_tiles import (
    Chart, basic_price, cost, elementary, elementary_lemma, exchange, load_charts, rectangle_cost,
)
from verify_tight_ring_small_deficits import physical
from wrapped4_bridge import rotate_linear
from wrapped4_general import shifted, undo
from wrapped4_neighboring_pair_outliers import transpose


def reference(widths):
    v = list(elementary(widths))
    starts = []
    site = 0
    for k in widths:
        starts.append(site)
        site += k + 1
    return v, starts


def target_steps(widths, target):
    """Move the named negative targets left from the reference in the balanced periodic lift."""
    current, starts = reference(widths)
    n = len(current)
    positives = set(starts)
    negatives = [i for i in range(n) if i not in positives]
    assert sorted(x % n for x in target) == list(range(n))
    assert sum(target) == n*(n-1)//2
    assert all(target[i] <= i-1 for i in negatives)
    assert all(target[j % n]+(j//n)*n > target[i]
               for group in (starts, negatives) for i,j in zip(group,group[1:]+[group[0]+n]))
    owner = list(range(n))
    for i,x in enumerate(current):
        owner[x] = i
    steps = []
    while any(current[i] > target[i] for i in negatives):
        for i in negatives:
            x = current[i]
            if x == target[i]:
                continue
            j = owner[(x-1)%n]
            if j in positives:
                break
        else:
            raise AssertionError('A blocked negative must have a blocked predecessor.')
        owner[x%n],owner[(x-1)%n] = j,i
        current[i] -= 1
        current[j] += 1
        steps.append((x-1)%n)
    assert current == list(target)
    assert len(steps) == sum(i-1-target[i] for i in negatives)
    if all(target[i] > i for i in starts):
        assert widths.count(0) <= len(steps)
    return steps


@cache
def parents(n):
    root = tuple(range(n))
    seen = {root:(root,0)}
    queue = deque([root])
    while queue:
        p = queue.popleft()
        for j in range(1,n-2):
            for g in (j,-j):
                y = list(p)
                rotate_linear(y,g)
                v = tuple(y)
                if v not in seen:
                    seen[v] = p,-g
                    queue.append(v)
    return seen


def local_action(v, at, n):
    size = len(v)
    host = max(6,size)
    origin = max(0,at+size-host)
    assert origin+host <= n and n >= host
    shift = at-origin
    p = tuple(range(shift))+tuple(shift+x for x in v)+tuple(range(shift+size,host))
    path = []
    while (j := parents(host)[p][1]):
        p = parents(host)[p][0]
        path.append(j)
    return list(shifted(path,origin,n))


@cache
def zero_ledgers():
    rows = {}
    for line in Path(__file__).with_name('tight_ring_zero_width_triples.txt').read_text().splitlines():
        a,b,c,kind,data = line.split(maxsplit=4)
        k = tuple(map(int,(a,b,c)))
        assert k not in rows and min(k) == 0
        if kind == 'actions':
            u,v = data.split()
            pair = [tuple(ord(ch)-97 for ch in x) for x in (u,v)]
            assert all(sorted(z) == list(range(3+sum(k))) for z in pair)
        else:
            assert kind == 'words'
            pair = [tuple(map(int,x.split())) for x in data.split('|')]
        rows[k] = kind,pair
    return rows


def small_chart(k, at, n):
    kind,pair = zero_ledgers()[k]
    if kind == 'actions':
        front,back = (local_action(v,at,n) for v in pair)
    else:
        assert all(1 <= abs(g) <= sum(k) for w in pair for g in w)
        front,back = (list(shifted(w,at,n)) for w in pair)
    return Chart(3+sum(k),3,front,back)


def merge(left,right,at,n):
    a,b = left.size-left.lower,left.lower
    c,d = right.size-right.lower,right.lower
    def cross(x,y,site):
        return exchange(x,y,site,n) if x and y else []
    return Chart(left.size+right.size,b+d,
                 left.front+right.front+cross(a,d,at+b),
                 cross(c,b,at+a)+left.back+right.back)


def tile(k, at, n, charts):
    if len(k) == 1:
        return Chart(1+k[0],1,[],[])
    choices = []
    tab = charts.get((len(k),elementary(k)))
    if tab is not None:
        choices.append(Chart(tab.size,tab.lower,list(shifted(tab.front,at,n)),list(shifted(tab.back,at,n))))
    if k in zero_ledgers():
        choices.append(small_chart(k,at,n))
    if len(k) <= 3:
        for cut in range(1,len(k)):
            left = tile(k[:cut],at,n,charts)
            right = tile(k[cut:],at+left.size,n,charts)
            choices.append(merge(left,right,at,n))
    return min(choices,key=cost)


def check_zero_charts():
    exceptions = set()
    # Four rectangle errors are at most 14 each. At local negative population
    # k>=14 this gives 3C <= 56-k <= 3k, and e-1+3z >= k at z>=1.
    assert 56-14 == 3*14
    tests = turns = 0
    for k in product(range(14),repeat=3):
        K = sum(k)
        z = k.count(0)
        if not z or K > 13:
            continue
        e = sum(max(0,x-1) for x in k)
        cap = K+e-1+3*z
        if basic_price(k) <= cap:
            continue
        exceptions.add(k)
        v = elementary(k)
        N = len(v)
        root = [(x+3)%N for x in v]
        host = max(6,N)
        for at in range(host-N+1):
            ch = small_chart(k,at,host)
            assert cost(ch) <= cap
            local = root.copy()
            for word,back in ((ch.front,False),(ch.back,True)):
                # Translate one part of the chart into a possibly padded ambient
                # line. Afterwards the padding is fixed and the same offset is available again.
                if back:
                    local = [(local[(i+3)%N]-3)%N for i in range(N)]
                p = list(range(host))
                p[at:at+N] = [at+x for x in local]
                for g in word:
                    rotate_linear(p,g)
                assert p[:at]==list(range(at)) and p[at+N:]==list(range(at+N,host))
                local = [x-at for x in p[at:at+N]]
            assert local == list(range(N))
            tests += 1
            turns += cost(ch)
    assert exceptions == zero_ledgers().keys() and len(exceptions)==23
    return tests,turns


def perimeter_errors():
    err = lambda a,b: 3*rectangle_cost(a,b)-a*b
    for k in range(2,32):
        for other in range(40):
            assert 6-4*k+err(other,1) <= 12
            for l in range(k+1):
                # With a two-row terminal and one remaining negative, m is
                # at least five, and the total negative population exceeds m.
                if other == 1 and k+l+1 < 6:
                    continue
                zt = int(l==0)
                excess = 9-4*(k+l)-12*zt+err(k,1)+err(l,1)+err(other,2)
                assert excess <= 25
    assert max(err(u,1) for u in range(30))==14 and max(err(u,2) for u in range(30))==10


def circle_chart(widths, charts):
    m,K = len(widths),sum(widths)
    n = m+K
    q = m%3
    if q:
        assert widths[0] == max(widths)
    start = q
    end = q+sum(widths[:q])
    part = []
    while start<m:
        if widths[start:start+6] == (1,)*6:
            size = 6
        else:
            size = 3
        sub = tile(widths[start:start+size],end,n,charts)
        part.append(sub)
        end += sub.size
        start += size
    assert end==n
    first = q+sum(widths[:q])
    if part:
        bulk = part[0]
        for sub in part[1:]:
            bulk = merge(bulk,sub,first,n)
        if not q:
            return bulk
    terminal = tile(widths[:q],0,n,charts)
    return merge(terminal,bulk,0,n) if part else terminal


def example_target(widths,t,rng):
    w,starts = reference(widths)
    positives = set(starts)
    n = len(w)
    for _ in range(t):
        loc = {x%n:i for i,x in enumerate(w)}
        pairs = [(j,loc[(w[j]-1)%n]) for j in range(n) if j not in positives and loc[(w[j]-1)%n] in positives]
        stationary = [(a,b) for a,b in pairs if w[b]==b]
        a,b = rng.choice(stationary or pairs)
        w[a] -= 1
        w[b] += 1
    assert all(w[b]>b for b in positives)
    return w


def signed_examples(charts):
    rng = Random(281154)
    tally = []
    for m in (12,13,14,18,19,20,27,28,29):
        for z,t,d in ((0,1,21),(1,1,21),(2,4,31),(3,7,40)):
            k = [1]*m
            for i in range(z):
                k[1+2*i]=0
            for _ in range(d+z):
                k[rng.choice([i for i,x in enumerate(k) if x])]+=1
            pivot = k.index(max(k))
            k = tuple(k[pivot:]+k[:pivot])
            mK = m*sum(k)
            n = m+sum(k)
            # A cyclic cut at a marked triple prevents splitting an empty run
            # across the ends when the positive quota is divisible by three.
            if not m%3:
                assert k[0]>=2
            ch = circle_chart(k,charts)
            base, _ = reference(k)
            word = ch.front+list(shifted(ch.back,m,n))
            p = [(x+m)%n for x in base]
            physical(p,word)
            assert 3*len(word)-mK<=3*d+12*z+(0,12,25)[m%3]
            target = example_target(k,t,rng)
            for x in target_steps(k,target):
                pos = (x+m)%n
                word = undo(restore_adjacent(n,pos,undo(word)))
            physical([(x+m)%n for x in target],word)
            assert 3*len(word)-mK<=3*d+12*z+9*t+(0,12,25)[m%3]
            assert len(word)<=(n*n//4+4)//3
            tally.append(len(word))
    return len(tally),sum(tally)


def correction(widths,target):
    """Describe the physical correction without making an order assumption on either class."""
    base,pos = reference(widths)
    n = len(base)
    positive = set(pos)
    neg = [i for i in range(n) if i not in positive]
    assert sorted(x%n for x in target)==list(range(n)) and sum(target)==sum(base)
    assert all(target[i]>i for i in pos) and all(target[i]<i for i in neg)
    t = sum(i-1-target[i] for i in neg)
    z = widths.count(0)
    later = sum(target[i]>base[i] for i in pos)
    inside = sum(target[i]<base[i] for i in pos)
    through = sum(sum((target[i]-j)//n - (i-j)//n for j in pos) for i in pos)
    A = sum(max(0,base[i]-target[i]) for i in pos)
    assert z<=later<=through and through+inside<=t
    assert A <= sum(max(0,k-1) for k in widths)
    u = [0]*n
    for y,x in zip(base,target):
        u[y]=x
    changed = sum(x%n!=i for i,x in enumerate(u))
    negative = sum(max(0,i-x) for i,x in enumerate(u))
    assert changed<=2*t and negative==t+A
    if t==1:
        assert changed==2 and A==0
    return t,z,A,changed,u


def factor_on_line(p):
    """Remove a maximum of each nontrivial cycle by a source or a target transposition."""
    p = list(p)
    front,back = [],[]
    while any(i!=x for i,x in enumerate(p)):
        high = max(i for i,x in enumerate(p) if i!=x)
        prev,nxt = p.index(high),p[high]
        assert prev<high and nxt<high
        if prev>=nxt:
            front.append((prev,high))
        else:
            back.append((nxt,high))
        p[prev],p[high]=nxt,high
    return front+list(reversed(back))


def correction_word(u):
    n = len(u)
    occupied = {(pos+1)%n for i,x in enumerate(u) for pos in range(x,i)}
    if len(occupied)<n:
        seam = min(set(range(n))-occupied)
        line = [u[(seam+i)%n]+n*((seam+i)//n)-seam for i in range(n)]
        assert sorted(line)==list(range(n))
        pairs = factor_on_line(line)
        total = sum(abs(a-b) for a,b in pairs)
        assert total == sum(max(0,i-x) for i,x in enumerate(u))
        pairs = [((a+seam)%n,(b+seam)%n) for a,b in pairs]
    else:
        seen = set()
        pairs = []
        for i in range(n):
            if i in seen:
                continue
            cycle = []
            while i not in seen:
                seen.add(i)
                cycle.append(i)
                i = u[i]%n
            pairs.extend(reversed(list(zip(cycle,cycle[1:]))))
        total=sum(min((a-b)%n,(b-a)%n) for a,b in pairs)
        assert total<=sum(abs(i-x) for i,x in enumerate(u))
    moved = sum(i!=x%n for i,x in enumerate(u))
    assert len(pairs)<=max(0,moved-1)
    w = []
    for a,b in pairs:
        w.extend(transpose(n,a,b))
    assert 3*len(w)<=2*total+13*len(pairs)
    physical([x%n for x in u],w)
    return w


def unordered_controls(charts):
    total=one=0
    for n in range(2,10):
        for v in permutations(range(n)):
            if any(i==x for i,x in enumerate(v)):
                continue
            pos = [i for i,x in enumerate(v) if i<x]
            assert pos[0]==0
            widths = [j-i-1 for i,j in zip(pos,pos[1:]+[n])]
            t,z,A,moved,u = correction(widths,v)
            if n>=6 and n<=8:
                correction_word(u)
            if t==1:
                assert all(v[i]<v[j] for i,j in zip(pos,pos[1:]))
                neg = [i for i,x in enumerate(v) if i>x]
                assert all(v[i]<v[j] for i,j in zip(neg,neg[1:]))
                one+=1
            total+=1
    cases=[]
    for m in (12,13,14,27,28,29):
        for d in (32,40,64):
            # Cyclically tile the reference starting at its wide positive row.
            # The preceding positive overshoots that row's target, which gives
            # an unordered pair, while the wide row itself moves just one site.
            k=(d+1,)+(1,)*(m-1)
            base,pos=reference(k)
            n=len(base)
            v=base.copy()
            v[1]-=1
            v[2]-=1
            v[0]=1
            v[pos[-1]]=base[0]+n
            t,z,A,s,u=correction(k,v)
            assert (t,z,A,s)==(2,0,d,4)
            ch=circle_chart(k,charts)
            baseword=ch.front+list(shifted(ch.back,m,n))
            w=baseword+list(shifted(correction_word(u),m,n))
            physical([(x+m)%n for x in v],w)
            assert 3*len(w)-m*sum(k)<=3*d+12*z+(0,12,25)[m%3]+2*(t+A)+13*(s-1)
            assert len(w)<=(n*n//4+4)//3
            cases.append(len(w))
    # Order-preserving relative lifts with large winding also test the
    # correction decomposition when the correction itself has no free cut.
    for m in range(4,9):
        for step in (3,2*m+1,2*m+3):
            v=[i+(step if i%2==0 else -step) for i in range(2*m)]
            _,_,_,_,u=correction([1]*m,v)
            correction_word(u)
    return total,one,len(cases),sum(cases)


def projection_controls():
    total = 0
    for n in range(2,10):
        for v in permutations(range(n)):
            if any(x==j for j,x in enumerate(v)):
                continue
            pos = [j for j,x in enumerate(v) if x>j]
            neg = [j for j,x in enumerate(v) if x<j]
            if not pos or not neg or pos[0]!=0 or any(
                    v[i]>=v[j] for group in (pos,neg) for i,j in zip(group,group[1:])):
                continue
            widths = [b-a-1 for a,b in zip(pos,pos[1:]+[n])]
            target_steps(widths,v)
            total += 1
    # Complete laps exercise the balanced lift and the closing adjacent edge.
    for m in range(4,13):
        for s in (1,3,5,2*m+1,4*m+1):
            v = [i+(s if i%2==0 else -s) for i in range(2*m)]
            assert len(target_steps([1]*m,v))==m*(s-1)
    return total


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    charts = load_charts()
    elementary_lemma(charts)
    perimeter_errors()
    for d in (21,22):
        assert 3*d+21+25<=d*d//4+4 and (d+2)**2//4-d*d//4>=6
    for d in (32,33):
        assert 5*d+84+25-13<=d*d//4+4 and (d+2)**2//4-d*d//4>=10
    assert 21*15780-45*100+3360+6*25<=132*(100**2//4+4)
    print('Local zero-width chart layouts and physical turns',check_zero_charts())
    print('Complete adjacent projection controls',projection_controls(),'and 45 periodic lifts')
    print('Full physical words with crossing surplus, boards and turns',signed_examples(charts))
    print('Unordered controls, t=1, full disordered examples and turns',unordered_controls(charts))
