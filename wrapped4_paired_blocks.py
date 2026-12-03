"""Stable placement of pairs and a sharp diameter test for doubled permutations."""
from functools import cache
from itertools import permutations, product
from pathlib import Path
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_rotation_words import rotation_word
from wrapped4_runs import rectangle


def invert_word(word):
    return [-v for v in reversed(word)]


def shift_word(word, offset, n):
    return [(1 if v>0 else -1)*(1+(abs(v)-1+offset)%n) for v in word]


def replay(source, word, circular=False):
    p = list(source)
    n = len(p)
    for v in word:
        i = abs(v)-1
        assert 0<=i<(n if circular else n-3)
        positions = [(i+j)%n for j in range(4)]
        before = [p[j] for j in positions]
        for j,pos in enumerate(positions):
            p[pos] = before[(j+(1 if v>0 else -1))%4]
    return p


def doubled(order):
    return [2*v+j for v in order for j in range(2)]


@cache
def seeds(name='paired_batch_words.txt'):
    records = {}
    data = Path(__file__).with_name(name).read_text()
    for line in data.splitlines():
        k,ordinal,code,left,*word = map(int,line.split())
        key = (k,ordinal,code,left)
        assert key not in records
        records[key] = word
    return records


@cache
def orders(k):
    return list(permutations(range(k)))


def verify_seeds(mixed=False):
    table=seeds('paired_boundary_words.txt') if mixed else seeds()
    required = set()
    for k in range(1,4):
        for ordinal,order in enumerate(orders(k)):
            for gaps in product(range(3),repeat=k):
                code = sum(x*3**i for i,x in enumerate(gaps))
                n = k+sum(gaps)
                last = 0
                small = []
                for i,v in enumerate(order):
                    small.append(n-k+v)
                    small.extend(range(last,last+gaps[i]))
                    last += gaps[i]
                inversion = sum(a>b for i,a in enumerate(small) for b in small[i+1:])
                state_order=doubled(small)
                if mixed:
                    barrier=2*(n-k)
                    state_order=[v+(v>=barrier) for v in state_order]+[barrier]
                for left in range(max(0,12-len(state_order))+1):
                    key = k,ordinal,code,left
                    required.add(key)
                    word = table[key]
                    host = max(12,len(state_order))
                    state = list(range(host))
                    state[left:left+len(state_order)] = [v+left for v in state_order]
                    assert replay(state,word)==list(range(host))
                    if mixed and k>=2:
                        digits=[sum(v>w for w in small[j+1:]) for j,v in enumerate(small) if v>=n-k]
                        assert 3*len(word)-(4*inversion+2*k)<=sum(2*((v+2)%3) for v in digits)
                    if not mixed:
                        assert 3*len(word)-4*inversion <= (4 if k==1 else 6)
    assert set(table)==required


def gather_right(order,wanted,offset,host,largest=3,mixed=False):
    """Place whole ordered pairs using a host of physical width host."""
    a = list(order)
    active = len(a)
    todo = len(wanted)
    word = []
    table = seeds('paired_boundary_words.txt') if mixed else seeds()
    while todo:
        k = 2 if mixed and todo==4 else min(largest,todo)
        target = wanted[todo-k:todo]
        ranks = {v:j for j,v in enumerate(target)}
        lo = 0
        while True:
            while lo<active and a[lo] not in ranks:
                lo += 1
            j = lo
            while j+3<=active and any(x in ranks for x in a[j:j+3]):
                j += 1
            if j+3>active:
                break
            for i in range(j-1,lo-1,-1):
                if a[i] in ranks:
                    word.extend(rectangle(2,6,offset+2*i))
                    a[i:i+4] = a[i+1:i+4]+[a[i]]
            lo += 3
        pattern, gaps = [],[]
        for v in a[lo:active]:
            if v in ranks:
                pattern.append(ranks[v])
                gaps.append(0)
            else:
                gaps[-1] += 1
        assert max(gaps)<=2
        code = sum(x*3**i for i,x in enumerate(gaps))
        start = offset+2*lo
        left = min(start,max(0,12-2*(active-lo)-int(mixed)))
        tail = table[k,orders(k).index(tuple(pattern)),code,left]
        word.extend(shift_word(tail,start-left,host))
        a[:active] = [v for v in a[:active] if v not in ranks]+target
        active -= k
        todo -= k
    return word


def gather_interval(order,wanted,offset,host):
    """Place ordered pairs at the left end of a physical subinterval."""
    reflected_offset = host-offset-2*len(order)
    best = None
    for largest in (3,2,1):
        mirrored = gather_right(order[::-1],wanted[::-1],reflected_offset,host,largest)
        word = [(-1 if v>0 else 1)*(host-2-abs(v)) for v in mirrored]
        if best is None or len(word)<len(best):
            best = word
    return best


def reflected(word,host):
    return [(-1 if v>0 else 1)*(host-2-abs(v)) for v in word]


def mixed_finish(before,after,host):
    """Sort [T, blanks, pair, blanks, S] to [all blanks, S, T, pair]."""
    assert (before+after)%3==0
    word=[]
    lo=0
    while before>=3:
        word.extend(rectangle(1,6,lo))
        before-=3
        lo+=6
    while after>=3:
        word.extend(rectangle(2,6,lo+1+2*before))
        word.extend(rectangle(1,6,lo))
        after-=3
        lo+=6
    size=4+2*(before+after)
    left=min(lo,12-size)
    finish=seeds('paired_boundary_finish.txt')[1,0,before+3*after,left]
    return word+shift_word(finish,lo-left,host)


def mixed_second(middle,upper,s,t,b,n):
    """Place upper pairs across a leading singleton, then place the fixed suffix."""
    l=(s-1)//2
    pairs=list(range(len(middle)-1,-1,-1))+[-j-1 for j in range(l)]
    k=len(upper)
    joined=t==s==1 and (len(middle)-k)%3==0 and k>=3
    prefix=upper[:-1] if joined else upper
    initial=gather_right(pairs,prefix[::-1],t,n,mixed=True)
    word=reflected(initial,n)
    if joined:
        placed=set(prefix)
        active=[v for v in pairs if v not in placed]
        j=active.index(upper[-1])
        word+=reflected(mixed_finish(j,len(active)-j-1,n),n)
    else:
        word+=rectangle(b,t,2*k)
    return word


@cache
def exchange_seeds():
    by_width = {}
    data = Path(__file__).with_name('paired_exchange_words.txt').read_text()
    for line in data.splitlines():
        a,b,c,d,left,*word = map(int,line.split())
        padding = by_width.setdefault((a,b,c,d),{})
        assert left not in padding
        padding[left] = word
    return by_width


def exchanged_input(sizes):
    """Ranks in orders A,B,C,D at the source and B,D,A,C at the target."""
    a,b,c,d = sizes
    return [*range(b+d,b+d+a), *range(b), *range(b+d+a,a+b+c+d), *range(b,b+d)]


@cache
def exchange_choice(z):
    options = []
    for y,words in exchange_seeds().items():
        if all(a>=b and (a-b)%3==0 for a,b in zip(z,y)):
            a,b,c,d = y
            waste = 3*max(map(len,words.values()))-(a*b+a*d+c*d)
            options.append((waste,sum(y),y))
    return min(options)


def four_exchange(sizes,host):
    """Exchange A,B,C,D into B,D,A,C, preserving order in every block."""
    s,b,c,t = sizes
    minimum = (1+(s-1)%6,2+(b-2)%6,2+(c-2)%6,1+(t-1)%6)
    waste,_,reduced = exchange_choice(minimum)
    front,back = [],[]
    lo = 0
    while s>reduced[0]:
        back.extend(rectangle(b+t,3,lo))
        s-=3
        lo+=3
    while b>reduced[1]:
        front.extend(rectangle(s,3,lo))
        b-=3
        lo+=3
    while c>reduced[2]:
        front.extend(rectangle(3,t,lo+s+b+c-3))
        c-=3
    while t>reduced[3]:
        back.extend(rectangle(3,s+c,lo+b+t-3))
        t-=3
    left = min(lo,12-sum(reduced))
    middle = exchange_seeds()[reduced][left]
    word = front+shift_word(middle,lo-left,host)+invert_word(back)
    s,b,c,t = sizes
    assert 3*len(word)<=s*b+s*t+c*t+waste
    return word


def longest_fixed_run(base):
    m=len(base)
    start,length = 0,0
    for i in range(m):
        if base[i]!=i or base[i-1]==(i-1)%m:
            continue
        h = 1
        while base[(i+h)%m]==(i+h)%m:
            h += 1
        if h>length:
            start,length=i,h
    return start,length


def gather_left(order,wanted,head,tail,host):
    """Extract a known fixed prefix, a general middle, and a known fixed suffix."""
    a = list(order)
    word = []
    if head:
        j = a.index(head[0])
        assert a[j:j+len(head)]==head and wanted[:len(head)]==head
        if j:
            word.extend(rectangle(2*j,2*len(head),0))
        del a[j:j+len(head)]
    middle = wanted[len(head):len(wanted)-len(tail)]
    # The active line ends at the original right boundary after its head is settled.
    mirrored = gather_right(a[::-1],middle[::-1],0,host)
    word.extend((-1 if v>0 else 1)*(host-2-abs(v)) for v in mirrored)
    if tail:
        assert a[-len(tail):]==tail and wanted[-len(tail):]==tail
        opposite = len(order)-len(wanted)
        if opposite:
            word.extend(rectangle(2*opposite,2*len(tail),2*(len(head)+len(middle))))
    return word


def solve(coarse):
    """Return a sorting word, canonical pair offset, defect, longest fixed run."""
    m = len(coarse)
    n = 2*m
    if n<12 or sorted(coarse)!=list(range(m)):
        raise ValueError("Expected a permutation of at least six ordered pairs.")
    lift = minimum_lift(coarse)
    b = max(v-i for i,v in enumerate(lift))
    base = [(v-b)%m for v in coarse]
    if base==list(range(m)):
        return rotation_word(n,2*b),b,0,m
    start,length = longest_fixed_run(base)
    area = sum(outgoing_counts(lift))
    defect = b*(m-b)-area
    fixed_total = sum(i==v for i,v in enumerate(base))
    need = b-sum(i<v for i,v in enumerate(base))
    best = None
    for l in range(max(0,need-(fixed_total-length)),min(length,need)+1):
        r = length-l
        for case,seam in enumerate((start,start+r,start+l)):
            sigma = [(base[(seam+i)%m]-seam)%m for i in range(m)]
            lower_head = list(range(l)) if case!=2 else []
            upper_head = list(range(l,l+r)) if case==0 else (list(range(r)) if case==2 else [])
            lower_tail = list(range(m-l,m)) if case==2 else []
            upper_tail = list(range(m-r,m)) if case==1 else []
            donor = set(lower_head+lower_tail+upper_head+upper_tail)
            fixed = [i for i,v in enumerate(sigma) if i==v and i not in donor]
            selected = set(lower_head+lower_tail+fixed[:need-l])
            selected.update(i for i,v in enumerate(sigma) if i<v)
            assert len(selected)==b
            lower = sorted(sigma[i] for i in selected)
            upper = [v for i,v in enumerate(sigma) if i not in selected]
            front = gather_left(sigma,lower,lower_head,lower_tail,n)
            back = gather_left(list(range(m)),upper,upper_head,upper_tail,n)
            word = shift_word(front,2*seam,n)+shift_word(invert_word(back),2*(seam+b),n)
            active1,active2 = b-l,m-b-r
            fixed_cost = (l*r,r*b,l*(m-b))[case]
            allowance = 2*(active1+active2+(active1%3!=0)+(active2%3!=0)+fixed_cost%3)
            assert 3*len(word)<=4*area+allowance
            if best is None or len(word)<len(best):
                best=word
    return best,b,defect,length


def solve_shifted(coarse, allow_inverse=True):
    """Sort a doubled permutation followed by one clockwise label shift."""
    m=len(coarse)
    n=2*m
    if n<12 or sorted(coarse)!=list(range(m)):
        raise ValueError("Expected a permutation of at least six ordered pairs.")
    original=[(v+1)%n for v in doubled(coarse)]
    lift=minimum_lift(original)
    b=max(v-i for i,v in enumerate(lift))
    assert b%2
    base=[((2*v+1-b)%n)//2 for v in coarse]
    if base==list(range(m)):
        return rotation_word(n,b),b,0,m
    start,g=longest_fixed_run(base)
    area=sum(outgoing_counts(lift))
    inv=sum(v>w for i,v in enumerate(base) for w in base[i+1:])
    q=sum(abs(v-i) for i,v in enumerate(base))-inv
    assert area==b*(n-b)-4*q
    fixed=sum(v==i for i,v in enumerate(base))
    lower_fixed=b//2-sum(v>i for i,v in enumerate(base))
    best=None
    for l in range(max(0,lower_fixed-(fixed-g)),min(g-1,lower_fixed)+1):
        s=2*l+1
        t=2*g-s
        seam=(2*start+t)%n
        fine=doubled(base)
        sigma=[(fine[(seam+i)%n]-seam)%n for i in range(n)]
        middle=[(sigma[s+2*i]-s)//2 for i in range(m-g)]
        a=(b-s)//2
        c=m-g-a
        selected={i for i,v in enumerate(middle) if v>i}
        ties=[i for i,v in enumerate(middle) if i==v]
        selected.update(ties[:a-len(selected)])
        assert len(selected)==a and min(a,c)>0
        lower=sorted(middle[i] for i in selected)
        upper=[v for i,v in enumerate(middle) if i not in selected]
        front=gather_interval(middle,lower,s,n)
        back=gather_interval(list(range(m-g)),upper,s,n)+four_exchange((s,2*c,2*a,t),n)
        if len(front)+len(back)>(m*m+4)//3:
            alternate=mixed_second(middle,upper,s,t,b,n)
            if len(alternate)<len(back):
                back=alternate
        word=shift_word(front,seam,n)+shift_word(invert_word(back),seam+b,n)
        assert 3*len(word)<=area+2*(m-g)+14
        if best is None or len(word)<len(best):
            best=word
    assert best is not None
    if allow_inverse and len(best)>(m*m+4)//3:
        opposite=[(base.index(i)+(n-b-1)//2)%m for i in range(m)]
        other,opposite_b,opposite_q,opposite_g=solve_shifted(opposite,False)
        assert (opposite_b,opposite_q,opposite_g)==(n-b,q,g)
        if len(other)<len(best):
            best=shift_word(invert_word(other),b,n)
    if fixed==m-2 and len(best)>(m*m+4)//3:
        from wrapped4_four_mark import four_mark_word
        best=four_mark_word(original,b)
    return best,b,q,g


def verify():
    verify_seeds()
    verify_seeds(mixed=True)
    end_table=seeds('paired_boundary_finish.txt')
    keys=set()
    for a,c in ((0,0),(1,2),(2,1)):
        nb=a+c
        raw=[2*nb+1,*range(2*a),2*nb+2,2*nb+3,*range(2*a,2*nb),2*nb]
        inversion=sum(v>w for i,v in enumerate(raw) for w in raw[i+1:])
        for left in range(13-len(raw)):
            key=1,0,a+3*c,left
            keys.add(key)
            word=end_table[key]
            state=list(range(12))
            state[left:left+len(raw)]=[v+left for v in raw]
            assert replay(state,word)==list(range(12))
            assert 3*len(word)-inversion<=2+2*((c+2)%3)
    assert keys==set(end_table)
    for sizes,words in exchange_seeds().items():
        n=sum(sizes)
        assert set(words)==set(range(13-n))
        for left,word in words.items():
            state=list(range(12))
            state[left:left+n]=[v+left for v in exchanged_input(sizes)]
            assert replay(state,word)==list(range(12))
    for sizes in product((1,3,5),(2,4,6),(2,4,6),(1,3,5)):
        assert exchange_choice(sizes)[0]<=10
        enlarged=tuple(v+6 for v in sizes)
        assert replay(exchanged_input(enlarged),four_exchange(enlarged,sum(enlarged)))==list(range(sum(enlarged)))
    # A failure of the sufficient test would have |b-c| <= 1 and lambda <= 1.
    for a,d,l,r in product(range(6),repeat=4):
        b,c=a+l,d+r
        for imbalance in (-1,0,1):
            if (b-c-imbalance)%6: continue
            lam=(a+d)%2
            excess=2*((a%3!=0)+(d%3!=0)+min(l*r%3,r*b%3,l*c%3))
            upper=4*b*c+excess-2*lam
            assert upper-upper%6<=4*b*c+imbalance**2+4
        left,right=2*(a+l)+1,2*(d+r)+1
        sizes=(1+2*(l%3),2+2*((d-1)%3),2+2*((a-1)%3),1+2*(r%3))
        excess=exchange_choice(sizes)[0]+2*((a%3!=0)+(d%3!=0))
        for imbalance in range(-3,4):
            if (d+r-a-l-imbalance)%6: continue
            threshold=(5,4,2,0)[min(abs(imbalance),3)]
            lam=threshold+((a+d-threshold)%2)
            upper=left*right+excess-2*lam
            assert upper-(upper-3)%6<=left*right+imbalance**2+4
    rng=Random(211161);total=sharp=clustered=oddsharp=0
    for m in (6,7,8,10,13,16,23,35,53):
        for _ in range(56):
            values=list(range(m))
            if _%3:
                h=rng.randrange(2,m+1)
                portion=values[:h]
                rng.shuffle(portion)
                if _%3==1:
                    for j in range(h):
                        if portion[j]==j:
                            z=(j+1)%h
                            portion[j],portion[z]=portion[z],portion[j]
                values[:h]=portion
            else:
                rng.shuffle(values)
            b=rng.randrange(m)
            v=[(x+b)%m for x in values]
            word,off,q,g=solve(v)
            assert replay(doubled(v),word,True)==list(range(2*m))
            relative=[(x-off)%m for x in v]
            f=sum(i==x for i,x in enumerate(relative))
            if 2*q>=m-g:
                assert len(word)<=(m*m+4)//3
                sharp+=1
            if f==g:
                assert 2*q>=m-g
                clustered+=1
            other,odd_b,odd_q,odd_g=solve_shifted(v)
            assert replay([(x+1)%(2*m) for x in doubled(v)],other,True)==list(range(2*m))
            threshold=(5,4,2,0)[min(abs(m-odd_b),3)]
            if 2*odd_q-(m-odd_g)>=threshold:
                assert len(other)<=(m*m+4)//3
                oddsharp+=1
            odd_fixed=sum((2*x+1-odd_b)%(2*m)==2*i for i,x in enumerate(v))
            if odd_fixed==odd_g:
                assert len(other)<=(m*m+4)//3
            total+=1
    print('Verified',len(seeds()),'pair-placement words and',
          sum(map(len,exchange_seeds().values())),'four-block words.')
    print('Replayed',2*total,'full paths.',sharp,'even-shift paths meet the sufficient test,',
          'including',clustered,'with one fixed run;',oddsharp,'odd-shift paths meet the test.')


if __name__=='__main__':
    verify()
