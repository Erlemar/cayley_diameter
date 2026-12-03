"""Count possible wrapped four-cycle exceptions by tracing both stable gatherings."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from random import Random

import numpy as np

from verify_guarded_charts import chart_depths

DEPTH = 3
UNKNOWN = 3
MODULUS = 100_000_000
SCALE = 1_000_000


def initial(depth):
    return (UNKNOWN,)*depth, UNKNOWN, 0


@lru_cache(None)
def advance(state, letter, digit, assigned, depth):
    """Keep ranks relative to the current length of the unremoved source prefix."""
    stack, previous, newer = state
    if letter=='F' and assigned:
        return (stack,0,0), int(previous==0)

    def decrement(x):
        return (x-1) % 3 if x!=UNKNOWN else UNKNOWN

    if letter in ('C','P'):
        rank = stack[digit] if digit<depth else UNKNOWN
        saved = int(rank!=UNKNOWN and rank==previous and digit<newer)
        stack = tuple(decrement(x) if j<digit else x for j,x in enumerate(stack) if j!=digit)
        stack = (stack+(UNKNOWN,))[:depth]
        previous = rank
        newer = min(digit, depth)
    else:
        saved = 0
        previous = decrement(previous)
        stack = tuple(map(decrement,stack))
    if letter in ('U','P'):
        stack = ((2,)+stack)[:depth]
        newer = min(depth,newer+1)
    return (stack,previous,newer), saved


def letters(k):
    return ([('F',0,0),('U',0,0)]+[('P',d,0) for d in range(k+1)]
            +[('N',0,d) for d in range(k+1)]
            +[('C',d,e) for d in range(k+1) for e in range(k+1)])


def reverse_band(c):
    return {'P':'N','N':'P'}.get(c,c)


def outgoing_weight(letter, k, x):
    c,d,e = letter
    def digits(a):
        return x**(2*a)/(1-x*x if a==k else 1)
    if c=='F':
        return 1
    if c=='U':
        return x/(1-x*x)
    if c=='P':
        return x*x*digits(d)
    if c=='N':
        return x*x*digits(e)
    return x*(1-x*x)*digits(d)*digits(e)


def enumerate_graph(k):
    alphabet = letters(k)
    blank = initial(k)
    states = [(blank,blank)]
    index = {states[0]:0}
    # The arrays are packed a row at a time, avoiding a Python object per transition.
    from array import array
    targets = array('i')
    rewards = bytearray()
    for front, rear in states:
        for c,d,e in alphabet:
            v,a = advance(front,c,d,True,k)
            w,b = advance(rear,reverse_band(c),e,False,k)
            nxt = v,w
            if nxt not in index:
                index[nxt] = len(states)
                states.append(nxt)
            targets.append(index[nxt])
            rewards.append(a+b)
    shape = len(states),len(alphabet)
    dest = np.frombuffer(targets,dtype=np.int32).reshape(shape)
    saved = np.frombuffer(rewards,dtype=np.uint8).reshape(shape)
    return dest,saved,alphabet


def exact_transfer():
    t = Fraction(2101,2500)
    k = DEPTH
    dest,saved,alphabet = enumerate_graph(k)
    assert dest.shape==(107680,26)
    prices = np.empty((len(alphabet),3),dtype=np.int64)
    for j,letter in enumerate(alphabet):
        for reward in range(3):
            z = MODULUS*outgoing_weight(letter,k,t**3)*t**(2*reward-6)
            prices[j,reward] = -(-z.numerator//z.denominator)
    coefficients = prices[np.arange(len(alphabet)),saved]
    assert len(alphabet)*int(coefficients.max())*SCALE < 2**63
    v = np.full(len(dest),SCALE,dtype=np.int64)
    for _ in range(60):
        y = np.sum(coefficients*v[dest],axis=1)
        v = y//(int(y.max())//SCALE+1)
        assert 0<int(v.min())<=int(v.max())<=SCALE
    y = np.sum(coefficients*v[dest],axis=1)
    assert 1000*int(y.max())<2**63 and 10458*MODULUS*SCALE<2**63
    assert np.all(1000*y < 10458*MODULUS*v)
    # Select an approximate maximizing row for display only. The preceding
    # integer comparisons prove the strict bound simultaneously on all rows.
    j = int(np.argmax(y/v))
    return len(dest),Fraction(int(y[j]),MODULUS*int(v[j]))


def diagram(order):
    n = len(order)
    inv = [order.index(i) for i in range(n)]
    stacks = [[],[]]
    result = []
    for i,(v,u) in enumerate(zip(order,inv)):
        if v==i:
            result.append(('F',0,0))
            continue
        digits = [0,0]
        for j,endpoint in enumerate((u,v)):
            if endpoint<i:
                stack = stacks[j]
                idx = stack.index(endpoint)
                digits[j] = len(stack)-1-idx
                stack.pop(idx)
        if v>i:
            stacks[0].append(i)
        if u>i:
            stacks[1].append(i)
        kind = ('U' if min(v,u)>i else 'C' if max(v,u)<i else 'P' if v>i else 'N')
        result.append((kind,*digits))
    assert stacks==[[],[]]
    return result


def check_labels(order,stream,front_at,reset):
    k = DEPTH
    selected = {i for i,j in enumerate(order) if j>i or (j==i and front_at[i])}
    actual = []
    for band in chart_depths(order,selected,0):
        actual.append({b[0] for a,b in zip(band,band[1:]) if a[1]<b[1] and (a[2]-b[2])%3==0})
    prev = [initial(k),initial(k)]
    counted = 0
    for i,(c,d,e) in enumerate(stream):
        if i in reset:
            prev = [initial(k),initial(k)]
        for j,(letter,digit) in enumerate(((c,d),(reverse_band(c),e))):
            prev[j],award=advance(prev[j],letter,min(k,digit),front_at[i] ^ bool(j),k)
            if award:
                assert i in actual[j]
                counted+=1
    return counted


def physical_checks():
    rng = Random(35009)
    cases = successes = 0
    for n,orders in [(8,permutations(range(8))),
                     (35,[tuple(rng.sample(range(35),35)) for _ in range(1500)])]:
        for p in orders:
            values = diagram(p)
            cut = rng.randrange(n)
            for masks,reset in [([True]*n,set()),([False]*n,set()),
                                ([i<cut for i in range(n)],{cut})]:
                successes += check_labels(p,values,masks,reset)
                cases+=1
    return cases,successes


if __name__=='__main__':
    states,ratio=exact_transfer()
    print(f'{states} states, all exact ratios below 10.458, largest observed {float(ratio):.9f}',flush=True)
    print('Physical chart tests and verified comparisons',physical_checks())
