"""Three ranks of clockwise and counterclockwise traffic in two cyclic color classes."""
from itertools import product
from random import Random

from verify_triple_tiles import turn
from wrapped4_general import shifted


def rank_shift(bits, k):
    n = len(bits)
    target = list(range(n))
    for color in (0,1):
        sites = [i for i,b in enumerate(bits) if b==color]
        step = k if color else -k
        for j,i in enumerate(sites):
            target[i] = sites[(j+step)%len(sites)]
    return target


def triple(bits, color):
    n = len(bits)
    return next((i for i in range(n) if all(bits[(i+j)%n]==color for j in range(3))), None)


def erasable_opposites(bits):
    n = len(bits)
    for first in (1,0):
        if triple(bits,first) is None:
            continue
        other = [i for i,x in enumerate(bits) if x!=first]
        if len(other)<3:
            continue
        for j,i in enumerate(other):
            a = (other[(j+1)%len(other)]-i-1)%n
            b = (other[(j+2)%len(other)]-other[(j+1)%len(other)]-1)%n
            if a%3==b%3==0:
                return first,i,a//3,b//3
    return None


def sweep_three(bits, start, color, word, passed=0):
    """Slide one stable triple once through all remaining sites (skipping equal colors)."""
    n = len(bits)
    for t in range(passed,n-3):
        s = (start+t if color else start-t-1)%n
        assert all(bits[(s+j)%n]==color for j in (range(3) if color else range(1,4)))
        opposite = (s+3 if color else s)%n
        if bits[opposite]!=color:
            move = -(s+1) if color else s+1
            turn(bits,move,True)
            word.append(move)


def direct_round(bits):
    """Return a perfect n-turn circulation when both colors can be erased in triples."""
    bits = list(bits)
    n = len(bits)
    first = triple(bits,1)
    if first is not None and triple(bits,0) is not None:
        work = bits[:]
        path = []
        sweep_three(work,first,1,path)
        sweep_three(work,triple(work,0),0,path)
        assert work==bits and len(path)==n
        return path
    witness = erasable_opposites(bits)
    if witness is None:
        return None
    color,origin,a,b = witness
    if color==0:
        reflected = [1-v for v in reversed(bits)]
        return [-(1 if m>0 else -1)*(1+(n-4-(abs(m)-1))%n) for m in direct_round(reflected)]
    pile = 3*(a+b)
    ordered = bits[origin:]+bits[:origin]
    work = [1]*pile+[0]*3+ordered[pile+3:]
    initial = work[:]
    path = []

    def across(start,count):
        for j in range(count):
            move = -(start-3*j+1)
            assert work[-move-1:-move+3]==[1,1,1,0]
            turn(work,move,True)
            path.append(move)

    # Send the first two zero labels far enough left to recreate the specified gaps.
    across(pile-3,a+b)
    across(pile-2,b)
    assert work==ordered
    split = len(path)
    across(3*a-2,a)
    across(pile-1,a+b)
    assert work[:pile+3]==[0]*3+[1]*pile
    sweep_three(work,pile,0,path,passed=pile)
    sweep_three(work,triple(work,1),1,path)
    assert work==initial and len(path)==n
    return list(shifted(path[split:]+path[:split],origin,n))


def minimum_uniform(bits,k):
    """A nonnegative rank shift is an adjacent geodesic exactly at this quota."""
    n = len(bits)
    p = sum(bits)
    q = n-p
    if not 0<p<n:
        return k==0
    value = min(sum((bits+bits)[i:i+q]) for i in range(n))
    return 0<=k<=value


def verify():
    examples = moves = 0
    for n in range(6,14):
        for data in product(range(2),repeat=n):
            bits = list(data)
            if min(sum(bits),n-sum(bits))<3:
                continue
            word = direct_round(bits)
            if word is None:
                continue
            x = rank_shift(bits,3)
            for m in word:
                turn(x,m,True)
            assert x==list(range(n))
            examples += 1
            moves += len(word)
    rng = Random(241122)
    for _ in range(250):
        n = rng.randrange(13,110)
        bits = [rng.randrange(2) for j in range(n)]
        p, q = sum(bits), n-sum(bits)
        if min(p,q)<3:
            continue
        P = [i for i,b in enumerate(bits) if b]
        N = [i for i,b in enumerate(bits) if not b]
        for k in range(min(p,q)):
            positive = [(P[(j+k)%p]-i)%n for j,i in enumerate(P)]
            negative = [(i-N[(j-k)%q])%n for j,i in enumerate(N)]
            assert minimum_uniform(bits,k)==(max(positive)+max(negative)<=n)
        word = direct_round(bits)
        if word is not None:
            k = 3*rng.randrange(1,6)
            x = rank_shift(bits,k)
            for m in word*(k//3):
                turn(x,m,True)
            assert x==list(range(n))
            examples+=1
            moves+=len(word)*(k//3)
    print('Replayed',examples,'circulations containing',moves,'four-turns')


if __name__=='__main__':
    verify()
