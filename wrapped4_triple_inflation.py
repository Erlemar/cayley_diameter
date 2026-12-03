"""Exact distances and physical words for a translated permutation of ordered triples."""
from itertools import permutations
from random import Random

from verify_triple_tiles import turn
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_rotation_words import rotation_word
from wrapped4_runs import gather, rectangle


def adjacent_distance(p):
    return sum(outgoing_counts(minimum_lift(p)))


def inflate(p, width, shift=0):
    n = width*len(p)
    return [(width*v+j+shift)%n for v in p for j in range(width)]


def adjacent_interpolation(p, width, shift):
    t,s = divmod(shift,width)
    r = len(p)
    left = adjacent_distance([(v+t)%r for v in p])
    right = adjacent_distance([(v+t+1)%r for v in p])
    return width*((width-s)*left+s*right)+s*(width-s)


def reflected_word(word,n):
    return [(-1 if m>0 else 1)*(1+(n-3-abs(m))%n) for m in word]


def sorting_word(x):
    """The source triples start at zero. Their destination grid may have any shift."""
    n = len(x)
    if n<9 or n%3 or sorted(x)!=list(range(n)):
        raise ValueError("Expected a permutation of at least nine sites in ordered triples")
    if any((x[i+j]-x[i]-j)%n for i in range(0,n,3) for j in (1,2)):
        raise ValueError("A source triple is split or out of order")
    if x[0]%3==2:
        return reflected_word(sorting_word([n-1-y for y in reversed(x)]),n)
    w = minimum_lift(x)
    b = max(v-i for i,v in enumerate(w))
    if all((v-i-b)%n==0 for i,v in enumerate(x)):
        return rotation_word(n,b)
    # Choose a chart ending at one of the fixed triples of R_{-b}x.
    r = n//3
    stop = next(i for i in range(0,n,3) if (x[i]-i-b)%n==0)
    seam = (stop+3)%n
    coarse = [((x[(seam+3*i)%n]-seam-b)%n)//3 for i in range(r)]
    assert coarse[-1]==r-1
    moving = {v for i,v in enumerate(coarse) if i<v}
    count,rem = divmod(b-3*len(moving),3)
    assert rem in (0,1) and count>=0
    fixed = [i for i,v in enumerate(coarse) if i==v and (not rem or i!=r-1)]
    assert count<=len(fixed)
    selected = moving | set(fixed[:count])
    source = coarse[:]
    widths = [3]*r
    if rem:
        source.append(r)
        widths[-1:] = [1,2]
        selected.add(r-1)
    orders = (source,list(range(len(widths))))
    wanted = (sorted(selected),[v for v in source if v not in selected])
    words = []
    for order,requests in zip(orders,wanted):
        word = []
        for start,left,right in gather(order,requests,widths):
            if left%3 and right%3:
                assert (left,right)==(b,2) and b>=4
            word.extend(rectangle(left,right,start))
        words.append(word)
    return list(shifted(words[0],seam,n))+list(shifted(undo(words[1]),b+seam,n))


def verify():
    cases = steps = 0
    for r in range(3,8):
        for p in permutations(range(r)):
            for c in range(3):
                x = inflate(p,3,c)
                length = adjacent_interpolation(p,3,c)
                assert length==adjacent_distance(x)
                word = sorting_word(x)
                unit = all((v-i)%len(x)==x[0] for i,v in enumerate(x)) and x[0] in (1,len(x)-1)
                assert len(word)==length//3+length%3+2*unit
                for m in word:
                    turn(x,m,True)
                assert x==list(range(3*r))
                cases += 1
                steps += len(word)
    rng = Random(201122)
    for _ in range(400):
        r,k = rng.randrange(3,28),rng.randrange(2,10)
        p = rng.sample(range(r),r)
        c = rng.randrange(k*r)
        assert adjacent_interpolation(p,k,c)==adjacent_distance(inflate(p,k,c))
    print('Verified',cases,'optimal words with',steps,'turns and 400 further interpolations')


if __name__=='__main__':
    verify()
