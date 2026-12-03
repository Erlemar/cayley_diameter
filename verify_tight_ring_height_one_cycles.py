"""Check the cycle structure and circular counts of strict height-one lifts."""
from collections import Counter
from functools import cache
from itertools import permutations
from math import comb, factorial


def cut_intervals(v):
    """Find all free edges on a line, rejecting an edge with two positive crossings."""
    flow = [0]*(len(v)+1)
    for i, y in enumerate(v):
        if i == y:
            return None
        if y > i:
            flow[i] += 1
            flow[y] -= 1
    intervals = []
    start = height = 0
    for i, delta in enumerate(flow[:-1]):
        height += delta
        if height > 1:
            return None
        if height == 0:
            intervals.append((start,i+1))
            start = i+1
    assert start==len(v)
    return intervals


def put_cycle(p, cycle):
    for i, j in zip(cycle,cycle[1:]+cycle[:1]):
        p[i] = j


def component_from_sites(start, end, positive):
    chain = [start,*positive,end-1]
    backward = [x for x in range(end-2,start,-1) if x not in positive]
    return chain+backward


def check_one(v, intervals):
    n = len(v)
    source = list(range(n))
    model = list(range(n))
    main, runs, auxiliary = [], [], []
    for start,end in intervals:
        internal = [j for j in range(start+1,end-1) if v[j]>j]
        put_cycle(source,component_from_sites(start,end,internal))
        main.append(start)
        i = 0
        while i<len(internal):
            first = internal[i]
            j = i+1
            while j<len(internal) and internal[j]==internal[j-1]+1:
                j += 1
            length = j-i
            runs.append((first,length))
            main.extend(range(first+1,first+length+1,2))
            evens = list(range(first,first+length+1,2))
            if length%2:
                main.extend(evens)
            else:
                auxiliary.append(evens)
            i = j
    assert tuple(source)==v
    put_cycle(model,main)
    for cycle in auxiliary:
        put_cycle(model,cycle)
    assert model==[(x+1)%n for x in v]
    m = sum(x>i for i,x in enumerate(v))
    c = len(intervals)
    t = m-c
    assert len(main)+sum(map(len,auxiliary))==m+len(runs)
    assert sum(i!=x for i,x in enumerate(model))==m+len(runs)-(len(main)==1)

    ordered = list(v)
    edges = []
    for i in range(1,n):
        j = i
        while j and ordered[j-1]>ordered[j]:
            ordered[j-1],ordered[j] = ordered[j],ordered[j-1]
            edges.append(j-1)
            j -= 1
    assert ordered==list(range(n))
    assert sorted(edges)==[j for lo,hi in intervals for j in range(lo,hi-1)]

    if t==2 and c>=2:
        base = list(range(n))
        support = sorted(main)
        put_cycle(base,support)
        if len(runs)==2:
            u = list(range(n))
            for a,length in runs:
                assert length==1
                u[a],u[a+1] = u[a+1],u[a]
            assert model==[u[base[u[i]]] for i in range(n)]
        else:
            a,length = runs[0]
            assert length==2 and len(support)==m-1 and auxiliary==[[a,a+2]]
            base[a],base[a+2] = a+2,a
            assert base==model
    return m,n-m,c,len(auxiliary)


@cache
def components(n):
    result = []
    for mask in range(1<<(n-2)):
        internal = [i+1 for i in range(n-2) if mask>>i&1]
        v = list(range(n))
        put_cycle(v,component_from_sites(0,n,internal))
        result.append(tuple(v))
    return result


def lists(n):
    if n==0:
        yield ()
    for length in range(2,n+1):
        for tail in lists(n-length):
            for v in components(length):
                yield v+tuple(length+x for x in tail)


@cache
def one_segment(m, k, aux):
    """Coefficient in xy (1+A)/(1-y(1+A)), A=sum x^l u^[l even]."""
    if m<1 or k<1 or aux<0:
        return 0
    # The k negative sites give k spaces for internal positive runs, possibly empty.
    @cache
    def spaces(slots, positive, even_runs):
        if min(positive,even_runs)<0:
            return 0
        if not slots:
            return int(positive==even_runs==0)
        return sum(spaces(slots-1,positive-l,even_runs-int(l>0 and l%2==0))
                   for l in range(positive+1))
    return spaces(k,m-1,aux)


@cache
def marked(m,k,c,aux):
    if c==0:
        return int(m==k==aux==0)
    return sum(one_segment(i,j,u)*marked(m-i,k-j,c-1,aux-u)
               for i in range(1,m-c+2) for j in range(1,k-c+2) for u in range(aux+1))


def verify():
    total = low = 0
    for n in range(2,15):
        counts = Counter()
        for v in lists(n):
            intervals = cut_intervals(v)
            assert intervals
            counts[check_one(v,intervals)] += 1
        total += sum(counts.values())
        if n<=9:
            arbitrary = Counter()
            for v in permutations(range(n)):
                intervals = cut_intervals(v)
                if intervals:
                    arbitrary[check_one(v,intervals)] += 1
            assert arbitrary==counts
            low += sum(arbitrary.values())
        for m in range(1,n):
            k = n-m
            for c in range(1,min(m,k)+1):
                by_cycles = [counts[m,k,c,j] for j in range((m-c)//2+1)]
                assert by_cycles==[marked(m,k,c,j) for j in range(len(by_cycles))]
                assert sum(by_cycles)==factorial(n-c-1)//(factorial(c-1)*factorial(m-c)*factorial(k-c))
                if m-c==2 and c>=2:
                    assert n*by_cycles[1]==c*n*comb(k,m-2)
                    assert 2*sum(by_cycles)==c*(m-1)*comb(k+1,m-1)
    print('Strict height-one line permutations through 14 sites',total,
          'also recovered from unrestricted permutations through nine sites',low,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
