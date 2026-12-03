"""Check the finite part of the theorem for three arbitrary labels outside ordered triples."""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import run

from verify_packet_exceptions import plan, prices


def layout(n, singles):
    starts = []
    i = 0
    while i < n:
        starts.append(i)
        i += 1 if i in singles else 3
    assert i == n and set(singles) <= set(starts)
    return set(starts)


def describe(sources, image):
    n = len(image)
    assert sorted(image) == list(range(n))
    targets = sorted(image[i] for i in sources)
    left, right = layout(n, sources), layout(n, targets)
    triple = left-set(sources)
    assert all(image[i] != i and image[i:i+3] == tuple(range(image[i],image[i]+3))
               for i in triple)
    q = (sum(abs(i-j) for i,j in enumerate(image))
         -sum(image[i] > image[j] for i in range(n) for j in range(i+1,n)))
    p = sum(image[i] > i for i in triple)
    signs = tuple((image[i] > i)-(image[i] < i) for i in sources)
    order = tuple(targets.index(image[i]) for i in sources)
    cuts = {}
    for cut in sorted(left & right):
        cell = bisect_left(sources,cut), bisect_left(targets,cut)
        cuts[cut] = (0,0) if cell == (len(sources),len(sources)) else cell
    return q, p, signs, order, cuts


@lru_cache(None)
def capacity(n,k,q,p,signs,order,b,cell):
    """Largest number of fixed triples this region can contain in a remaining case."""
    count = (n-3)//3-k
    area = b*(n-b)-q
    cap = (n*n//4+4)//3
    first_bad = cap+1+((cap+1-area) % 2)
    limit = 3*first_bad-area-1
    i,j = cell
    seq = tuple((i+h)%3 for h in range(3))
    order_here = tuple((order[t]-j)%3 for t in seq)
    best = count+1
    for flags in product(*[(1,) if z>0 else (0,) if z<0 else (0,1) for z in signs]):
        required = b-3*p-sum(flags)
        if not 0 <= required <= 3*count:
            continue
        lower = tuple(flags[t]+(order[t]<j)-(t<i) for t in seq)
        assert all(x in (0,1) for x in lower)
        for g in range(min(4,count,best-1)+1):
            for e in range(required % 3, 3*g+1,3):
                if 0 <= required-e <= 3*(count-g) and plan(order_here,lower,3*g,e)[0]<=limit:
                    best = g
                    break
            if best==g:
                break
    return best-1


@lru_cache(None)
def unresolved(k,q,p,signs,order,cells):
    result = []
    movers = 3*k+sum(v!=0 for v in signs)
    if movers<=6:
        return result
    for n in range(21,51,3):
        f = (n-3)//3-k
        if f<0:
            continue
        pos = 3*p+signs.count(1)
        neg = 3*(k-p)+signs.count(-1)
        for b in range(pos,n-neg+1):
            deficit = n*n//4-b*(n-b)+q
            if not 6<=deficit<=19:
                continue
            caps = tuple(capacity(n,k,q,p,signs,order,b,cell) for cell in cells)
            if min(caps)>=0 and sum(caps)>=f:
                result.append((n,b,caps))
    return result


def expanded_orders(image, cuts, cells, capacity_by_cell, fixed_count):
    sites = tuple(cuts)
    capacities = dict(zip(cells,capacity_by_cell))
    additions = [0]*len(image)
    def generate(i, remaining):
        if i==len(sites):
            if remaining:
                return
            shift = 0
            new = []
            for j,amount in enumerate(additions):
                shift += 3*amount
                new.append(j+shift)
            result = list(range(len(image)+3*fixed_count))
            for j,target in enumerate(image):
                result[new[j]]=new[target]
            yield result
            return
        cut = sites[i]
        cell = cuts[cut]
        high = min(capacities[cell],remaining)
        low = remaining if i+1==len(sites) else 0
        for a in range(low,high+1):
            additions[cut] = a
            capacities[cell] -= a
            yield from generate(i+1,remaining-a)
            capacities[cell] += a
        additions[cut] = 0
    yield from generate(0,fixed_count)


@lru_cache(maxsize=65536)
def canonical(image):
    n = len(image)
    inverse = [0]*n
    for i,j in enumerate(image):
        inverse[j]=i
    # The first image of a conjugate is the signed displacement at its seam.
    # Inversion negates the displacement multiset.
    first = min(min((j-i)%n,(i-j)%n) for i,j in enumerate(image))
    return min(tuple(((order[(r+d*i)%n]-r)*d) % n for i in range(n))
               for order in (image,inverse) for r,j in enumerate(order) for d in (-1,1)
               if ((j-r)*d)%n==first)


def read_words():
    path = Path(__file__).with_name('three_exception_words.txt')
    seen = set()
    total = 0
    for text in path.read_text().splitlines():
        n,*numbers = map(int,text.split())
        original = tuple(numbers[:n])
        length,*word = numbers[n:]
        assert len(word)==length<=(n*n//4+4)//3
        assert canonical(original)==original and original not in seen
        state = list(original)
        for move in word:
            assert 1<=abs(move)<=n
            at = [(abs(move)-1+i)%n for i in range(4)]
            old = [state[i] for i in at]
            for k,i in enumerate(at):
                state[i]=old[(k+(1 if move>0 else -1))%4]
        assert state==list(range(n))
        seen.add(original)
        total += length
    return seen,total


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('enumerator',type=Path,help='compiled enumerate_three_exceptions.cpp')
    args = parser.parse_args()
    tables = [[24],[24,20,20,24],[24,20,10,8,10,20,24],
              [24,20,10,8,10,10,8,10,20,24],[24,20,10,8,10,10,6,10,10,8,10,20,24]]
    for i,row in enumerate(tables):
        assert prices(3,3*i)==row
    records = run([str(args.enumerator.resolve())],check=True,capture_output=True,text=True).stdout
    base_count = Counter()
    parent_count = 0
    survivors = set()
    for row in records.splitlines():
        k,*v=map(int,row.split())
        source, image = tuple(v[:3]),tuple(v[3:])
        assert len(image)==3*k+3
        q,p,signs,order,cuts = describe(source,image)
        assert q<=19
        base_count[k] += 1
        cells = tuple(sorted(set(cuts.values())))
        for n,b,caps in unresolved(k,q,p,signs,order,cells):
            for sigma in expanded_orders(image,cuts,cells,caps,(n-len(image))//3):
                parent_count += 1
                survivors.add(canonical(tuple((v+b)%n for v in sigma)))
    bank,total = read_words()
    assert base_count=={0:6,1:72,2:876,3:4900,4:9515,5:5182,6:584}
    assert bank==survivors
    print('Reduced bases by moving triple count',dict(sorted(base_count.items())))
    print('Remaining parents',parent_count,'orbits',dict(sorted(Counter(map(len,bank)).items())))
    print('Replayed',len(bank),'sharp-cap words with',total,'turns')


if __name__=='__main__':
    main()
