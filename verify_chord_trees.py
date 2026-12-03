"""Verify interval divisibility and winding changes for noncrossing chord diagrams."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from random import Random

from wrapped4_general import outgoing_counts


def dyck_pairs(h):
    """Generate each rooted noncrossing diagram by its opening/closing parentheses."""
    def build(left, depth, bits):
        if not left and not depth:
            yield bits
        if left:
            yield from build(left-1,depth+1,(bits<<1)|1)
        if depth:
            yield from build(left,depth-1,bits<<1)
    yield from build(h,0,0)


def mate_array(bits,n):
    mate = [-1]*n
    stack = []
    for i in range(n):
        if bits & (1 << (n-1-i)):
            stack.append(i)
        else:
            j = stack.pop()
            mate[i],mate[j] = j,i
    assert not stack
    return tuple(mate)


def cut_regions(mate):
    # A region is identified by the set of chords separating it from cut zero.
    seen = []
    mask = 0
    for i,j in enumerate(mate):
        seen.append(mask)
        mask ^= 1 << min(i,j)
    assert mask == 0
    return seen


def rotate(mate,s):
    n = len(mate)
    return tuple((mate[(s+i)%n]-s)%n for i in range(n))


@cache
def branches(vertices):
    if not vertices:
        return ('(())',)
    return tuple('('+a+b+')' for i in range(vertices)
                 for a in branches(i) for b in branches(vertices-1-i))


def generated(h):
    vertices = h//3-1
    diagrams = set()
    for i in range(vertices):
        for a in branches(i):
            for b in branches(vertices-1-i):
                # Start the contour at the end of a terminal path of two edges.
                contour = '(('+a+b+'))'
                bits = int(''.join('1' if c == '(' else '0' for c in contour),2)
                root = mate_array(bits,2*h)
                diagrams.update(rotate(root,s) for s in range(2*h))
    return diagrams


def check_lift(mate, flipped):
    n = len(mate)
    h = n//2
    lift = [0]*n
    predicted = [0]*n
    stack = []
    nesting_flips = 0
    for i,j in enumerate(mate):
        if i > j:
            assert stack.pop() == j
            nesting_flips -= int(j in flipped)
            continue
        children = (j-i-1)//2
        if i in flipped:
            lift[i],lift[j] = j+h,i-h
            predicted[i],predicted[j] = h+2*children+1+nesting_flips,nesting_flips
            nesting_flips += 1
        else:
            lift[i],lift[j] = j-h,i+h
            predicted[i],predicted[j] = children+nesting_flips,h-1-children+nesting_flips
        stack.append(i)
    assert not stack and sum(v-i for i,v in enumerate(lift)) == 0
    assert outgoing_counts(lift) == predicted
    assert sum(predicted) == h*(h-1)+2*sum(mate[i]-i for i in flipped)
    return predicted


def verify():
    rng = Random(812427)
    counts = {}
    geometries = tests = 0
    for h in range(1,13):
        primitive = set()
        for number,bits in enumerate(dyck_pairs(h)):
            mate = mate_array(bits,2*h)
            regions = cut_regions(mate)
            degrees = Counter(regions)
            bad = sum(mate[(i+1)%(2*h)] != (mate[i]-1)%(2*h) for i in range(2*h))
            assert bad == sum(v for v in degrees.values() if v >= 3)
            if h%3 == 0 and len({(i%6,t) for i,t in enumerate(regions)}) == 2*h:
                primitive.add(mate)
            if h <= 5 or number%211 == 0:
                openings = [i for i,j in enumerate(mate) if i < j]
                if h <= 5:
                    subsets = (set(t) for k in range(h+1) for t in combinations(openings,k))
                else:
                    subsets = (set(),{i for i in openings if rng.randrange(2)})
                for selected in subsets:
                    check_lift(mate,selected)
                    tests += 1
            geometries += 1
        if h%3 == 0:
            counts[h] = len(primitive)
            if h > 3:
                assert primitive == generated(h)
    for h in range(6,28,3):
        v = h//3-1
        diagrams = generated(h)
        assert len(diagrams)*(v+1)*(v+2) == 2*h*comb(2*v,v)
        for mate in rng.sample(sorted(diagrams),min(50,len(diagrams))):
            # A nonleaf corner gives a linear cut with every circular leaf visible.
            start = next(i for i in range(2*h) if mate[i] != (i-1)%(2*h))
            mate = rotate(mate,start)
            leaves = {i for i,j in enumerate(mate) if j == i+1}
            assert len(leaves) == v+2
            rows = check_lift(mate,leaves)
            assert rows.count(0) == v+2 and all(c == 0 or c%3 == 1 for c in rows)
            tests += 1
    print(f'Checked {geometries} noncrossing diagrams and {tests} lift codes.')
    print('Indecomposable counts by chord number',counts)


if __name__ == '__main__':
    verify()
