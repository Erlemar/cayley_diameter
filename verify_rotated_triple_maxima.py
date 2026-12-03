"""Verify exact maxima over all destination rotations and the sharp sparse-support threshold."""
from collections import Counter, deque
from itertools import permutations
from math import factorial

from verify_fixed_label_bound import q_value
from verify_triple_tiles import turn
from wrapped4_triple_inflation import inflate, sorting_word


def shift_table(n,t):
    return bytes.maketrans(bytes(range(n)),bytes((i+t)%n for i in range(n)))


def distances(n,width):
    # Left multiplication by a generator acts on the values of the permutation.
    start = bytes(range(n))
    generators = []
    for i in range(n):
        for sign in ((1,) if width==2 else (-1,1)):
            image = list(range(n))
            for j in range(width):
                image[(i+j)%n] = (i+(j+sign)%width)%n
            generators.append(bytes.maketrans(start,bytes(image)))
    seen = {start:0}
    work = deque([start])
    while work:
        p = work.popleft()
        length = seen[p]+1
        for step in generators:
            v = p.translate(step)
            if v not in seen:
                seen[v] = length
                work.append(v)
    assert len(seen)==factorial(n)
    return seen


def optimal_pattern(n):
    h = n//2
    if n%2:
        return [2*i%n for i in range(n)]
    return [2*i+i%2 for i in range(h)]+[2*i+1-i%2 for i in range(h)]


def check_minimax(n):
    p = optimal_pattern(n)
    assert sorted(p)==list(range(n))
    offsets = Counter((i-a)%n for i,a in enumerate(p))
    neg = sum(v<i for i,v in enumerate(p))
    q = q_value(p)
    initial = q
    values = []
    for t in range(n):
        if n%2:
            expected = initial
        elif n//2%2 or t%2==0:
            expected = initial+t%2
        else:
            expected = initial+(-1 if t<n//2 else 1)
        assert q==expected
        if n<=35 or t in (0,1,n//2,n-1):
            assert q==q_value([(v+t)%n for v in p])
        values.append(q)
        q += n-1-2*neg
        neg += 1-offsets[(t+1)%n]
    assert q==initial and min(values)==n*n//8-(n%4==0)


def odd_minimizers(n):
    return {bytes(a*i%n for i in range(n)) for a in (2,(n+1)//2)}


def odd_uniqueness_control(n):
    # Root at the unique arrow of displacement zero. Build every permutation
    # with distinct displacement residues and test its ordinary Q directly.
    full=(1<<n)-1
    found=set()
    p=bytearray(n)
    def extend(i,sites,residues,q):
        if i==n:
            if q==n*n//8:
                found.add(bytes(p))
            return 1
        total=0
        free=full^sites
        while free:
            site=free&-free
            free-=site
            x=site.bit_length()-1
            k=1<<((x-i)%n)
            if residues&k:
                continue
            p[i]=x
            total+=extend(i+1,sites|site,residues|k,q+abs(x-i)-(sites>>(x+1)).bit_count())
        return total
    total=extend(1,1,1,0)
    assert found==odd_minimizers(n)
    print('Odd circle',n,'normalized complete mappings',total,'minimizers',len(found),flush=True)


def check():
    physical_nine = distances(9,4)
    boards = orbits = sparse = replays = turns = 0
    for m in range(3,10):
        bfs = distances(m,2)
        shifts = [shift_table(m,t) for t in range(m)]
        histogram = Counter()
        limit = (m+1)//2
        for index,tail in enumerate(permutations(range(1,m))):
            base = bytes((0,*tail))
            rotated = [base.translate(rule) for rule in shifts]
            values = [q_value(p) for p in rotated]
            q = min(values)
            lengths = [bfs[p] for p in rotated]
            coarse_max = m*m//4-q
            assert max(lengths)==coarse_max
            if m%2:
                assert (coarse_max==m*m//8)==(base in odd_minimizers(m))
            for t,p in enumerate(rotated):
                neg = sum(v<i for i,v in enumerate(p))
                assert values[(t+1)%m]-values[t]==m-1-2*neg
                active = [i for i,v in enumerate(p) if i!=v]
                pos = len(active)-neg
                for j in range(m):
                    loss = max(j*(m-j-2*neg),(m-j)*(j-2*pos))
                    assert values[(t+j)%m]-values[t]>=loss
                if len(active)<=limit:
                    compressed = [active.index(p[i]) for i in active]
                    assert q_value(compressed)==values[t]==q
                    sparse += 1
                if values[t]==q:
                    for h in (m//2,(m+1)//2):
                        assert lengths[(t+h)%m]==coarse_max
            fine = []
            for t in range(m):
                for s in range(3):
                    value = (3-s)*lengths[t]+s*lengths[(t+1)%m]+s*(3-s)
                    if q==0 and 3*t+s in (1,3*m-1):
                        value += 2
                    if m==3:
                        board = bytes(inflate(base,3,3*t+s))
                        assert value==physical_nine[board]
                    fine.append(value)
            best = (9*m*m+15)//12-3*q
            assert max(fine)==best and max(fine[::3])==3*coarse_max
            if m%2==0:
                assert max(v for v in fine if v%2!=best%2)==best-1
            if m<=6 or index%101==0:
                for width in (2,3,5):
                    p = rotated[index%m]
                    for j in range(width):
                        expected = width*((width-j)*values[index%m]+j*values[(index+1)%m])
                        assert q_value(inflate(p,width,j))==expected+j*(width-j)
                board = inflate(base,3,fine.index(best))
                word = sorting_word(board)
                assert len(word)==best
                for move in word:
                    turn(board,move,True)
                assert board==list(range(3*m))
                replays += 1
                turns += len(word)
            boards += m
            orbits += 1
            histogram[q] += 1
        print('Bins',m,'rotation orbits by minimum defect',dict(sorted(histogram.items())),flush=True)
        assert max(histogram)==m*m//8-(m%4==0)
    for n in range(3,201):
        check_minimax(n)
        k = (n+1)//2+1
        example = list(range(n-k))+list(range(n-k+1,n))+[n-k]
        shifted = [(v-1)%n for v in example]
        assert q_value(shifted)-q_value(example)==n+1-2*k<0
    assert boards==409110
    for n in (11,13):
        odd_uniqueness_control(n)
    print('Circular adjacent boards',boards,'rotation orbits',orbits,'sparse boards',sparse,
          'physical maximum words',replays,'turns',turns,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check()
