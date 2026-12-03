"""Embed stable local words into rotations and verify the radius-four theorem."""
from itertools import product
from random import Random

from wrapped4_general import shifted, undo
from wrapped4_prescribed_turns import exact_gather, prescribed, reflect
from wrapped4_rotation_words import parity_bound, rotation_distance
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


def reduce_colors(colors):
    """Unique reduced word on two letters with P^3=N^3=1, with a deletion log."""
    current = list(colors)
    removed = []
    i = 0
    while i+2<len(current):
        if current[i]==current[i+1]==current[i+2]:
            removed.append((i,current[i]))
            del current[i:i+3]
            i = max(0,i-2)
        else:
            i += 1
    return current,removed


def binary_word(width, letters):
    """Recover the required color of each label in a stable linear word."""
    source = [None]*width
    labels = list(range(width))
    for v in letters:
        s = abs(v)-1
        if not 0<=s<=width-4:
            raise ValueError("A local window exceeds the interval.")
        pattern = (1,0,0,0) if v>0 else (1,1,1,0)
        for token,color in zip(labels[s:s+4],pattern):
            if source[token] is not None and source[token]!=color:
                raise ValueError("The same ordinary label moves in both directions.")
            source[token]=color
        turn(labels,s,4,1 if v>0 else -1)
    if any(v is None for v in source):
        raise ValueError("Choose a single interval of visited sites.")
    return source,[source[i] for i in labels]


def common_padding(width, letters):
    source,target = binary_word(width,letters)
    u,first = reduce_colors(source)
    v,last = reduce_colors(target)
    assert u==v
    runs = []
    for x in u:
        if runs and runs[-1][0]==x:
            runs[-1][1]+=1
        else:
            runs.append([x,1])
    pad = [x for x,size in reversed(runs) for _ in range(3-size)]
    empty,inside = reduce_colors(u+pad)
    assert not empty
    return source+pad,first+inside,last+inside


def local_prefix(n, b, width, letters):
    """A rotation word with a prescribed locally stable nonwrapping prefix.

    The visited interval starts at site zero. Its completion to triples is
    padded on the right. Raises ValueError if neither orientation has room.
    """
    for mirror in (False,True):
        local = [(-1 if v>0 else 1)*(width-abs(v)-2) for v in letters] if mirror else list(letters)
        offset = n-b if mirror else b
        source,before,after = common_padding(width,local)
        positive = n-offset-source.count(1)
        negative = offset-source.count(0)
        h = (0,4,2)[negative % 3]
        if positive<0 or negative<h:
            continue
        base = [1]*positive+[0]*(negative-h)
        current,gather = exact_gather(base,after)
        initial,back = exact_gather(base,before,True)
        assert [1-v for v in initial]==source+base
        initial = [1-v for v in initial]
        for v in local:
            turn(initial,abs(v)-1,4,1 if v>0 else -1)
        assert current==initial
        word = local+gather
        if h:
            word += list(shifted(rectangle(n-offset,h,0),offset-h,n))
        word += list(shifted(undo(back),offset,n))
        if mirror:
            word = list(shifted([reflect(v,n) for v in word],width-1,n))
        assert word[:len(letters)]==list(letters) and len(word)==parity_bound(b*(n-b))
        return word
    raise ValueError("The prescribed word needs more sites of one color.")


def anchored_pair(n,b,v,w):
    """A shortest rotation word starting with two turns sharing at most one site."""
    a, c = abs(v)-1,abs(w)-1
    if (c-a) % n not in (3,n-3):
        return prescribed(n,b,[v,w])[0]
    start = a if (c-a) % n==3 else c
    local = list(shifted([v,w],-start,n))
    return list(shifted(local_prefix(n,b,7,local),start,n))


def validate(n,b,letters,word):
    assert list(letters)==word[:len(letters)] and len(word)==parity_bound(b*(n-b))
    p = [(i+b) % n for i in range(n)]
    for v in word:
        assert 1<=abs(v)<=n
        turn(p,abs(v)-1,4,1 if v>0 else -1)
    assert p==list(range(n))


def verify():
    for x,y in product((-1,1),repeat=2):
        initial,*_ = common_padding(7,[x,4*y])
        assert max(initial.count(0),initial.count(1))<=6
    rng = Random(713499)
    count = 0
    for n in range(20,46):
        for b in range(6,n-5):
            for step in (3,n-3):
                for x,y in product((-1,1),repeat=2):
                    s = rng.randrange(n)
                    letters = [x*(1+s),y*(1+(s+step) % n)]
                    validate(n,b,letters,anchored_pair(n,b,*letters))
                    count += 1
    for n in range(20,61):
        cap = (n*n//4+4)//3
        assert all(rotation_distance(n,b)+4<=cap for b in range(6))
    print("Shortest rotation words beginning with two touching turns",count)
    count = 0
    for _ in range(450):
        k = rng.randrange(1,8)
        width = 3*k+1
        letters = [rng.choice((-1,1))*(1+3*i) for i in range(k)]
        source,*_ = common_padding(width,letters)
        a,b = (source.count(c)+rng.randrange(4,13) for c in (1,0))
        validate(a+b,b,letters,local_prefix(a+b,b,width,letters))
        count += 1
    print("Longer local words grown to prescribed rotations",count)


if __name__ == "__main__":
    verify()
