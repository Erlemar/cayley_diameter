"""Check the size bound for balanced triple deletion at any fixed number of circular runs."""

from itertools import permutations
from random import Random


def features(order):
    positive = sum(v>i for i,v in enumerate(order))
    negative = sum(v<i for i,v in enumerate(order))
    inv = sum(v>w for i,v in enumerate(order) for w in order[i+1:])
    q = sum(abs(v-i) for i,v in enumerate(order))-inv
    return positive,negative,q


def expand(order,gaps):
    positions = []
    n = 0
    for g in gaps:
        positions.append(n)
        n += 1+g
    relative = list(range(n))
    for i,v in enumerate(order):
        relative[positions[i]] = positions[v]
    return relative


def check_support(order):
    moved = [i for i,value in enumerate(order) if i != value]
    rank = {value:i for i,value in enumerate(moved)}
    pi = [rank[order[i]] for i in moved]
    m = len(pi)
    inverse = [0]*m
    for i,value in enumerate(pi):
        inverse[value] = i
    openings = sum(i<pi[i] and i<inverse[i] for i in range(m))
    def upper_pairs(p):
        return sum(i<j<p[i]<p[j] for i in range(m) for j in range(i+1,m))
    def up_runs(p):
        return sum(value>i and (i==0 or p[i-1]+1!=value) for i,value in enumerate(p))
    up,down = upper_pairs(pi),upper_pairs(inverse)
    pos_runs,neg_runs = up_runs(pi),up_runs(inverse)
    q = features(order)[2]
    assert q == m-openings+up+down
    assert up >= openings-pos_runs and down >= openings-neg_runs
    assert m <= q+min(pos_runs,neg_runs)
    return min(pos_runs,neg_runs)


def check_unbalanced(order,gaps,b):
    m = len(order)
    p,v,q = features(order)
    n = m+sum(gaps)
    s,t = b-p,n-b-v
    residues = [g%3 for g in gaps]
    retained = max(sum(residues),s%3+t%3)
    if n>=15 and m+retained<15:
        retained += 3*((15-m-retained+2)//3)
    if n<15:
        retained = sum(gaps)
    assert sum(residues) <= retained <= sum(gaps)
    # Keep any needed triples in their original gaps.
    remaining = retained-sum(residues)
    for i,g in enumerate(gaps):
        kept = min(remaining,g-residues[i])
        assert kept%3 == 0
        residues[i] += kept
        remaining -= kept
    assert remaining == 0
    smallest = max(s%3,retained-t)
    reduced_s = smallest+(s-smallest)%3
    reduced_t = retained-reduced_s
    assert 0<=reduced_s<=s and 0<=reduced_t<=t and (t-reduced_t)%3==0
    size = m+retained
    reduced_b = p+reduced_s
    area = b*(n-b)
    reduced_area = reduced_b*(size-reduced_b)
    allowance = (2*b-n)**2//4
    assert area-reduced_area == 3*((n*n//4+4)//3-(reduced_area+allowance+4)//3)
    assert features(expand(order,residues)) == (p,v,q)
    fixed_runs = sum(g>0 for g in gaps)
    assert size <= max(17,q+check_support(order)+max(2*fixed_runs,4))
    return (s-reduced_s)!=(t-reduced_t)


def check_case(order,gaps,b):
    m = len(order)
    original = expand(order,gaps)
    n = len(original)
    p,v,q = features(order)
    assert features(original) == (p,v,q)
    s = b-p
    assert 0 <= s <= sum(gaps)
    selected = []
    for g in gaps:
        take = min(g,s)
        selected.append(take)
        s -= take
    complement = [g-x for g,x in zip(gaps,selected)]
    removed = [0]*m
    size = n
    while size>20:
        a = next((i for i,x in enumerate(selected) if x>=3),None)
        c = next((i for i,x in enumerate(complement) if x>=3),None)
        if a is None or c is None:
            break
        selected[a] -= 3
        complement[c] -= 3
        removed[a] += 3
        removed[c] += 3
        size -= 6
    small = [a+c for a,c in zip(selected,complement)]
    assert [a+c for a,c in zip(small,removed)] == gaps
    reduced = expand(order,small)
    assert len(reduced) == size and features(reduced) == (p,v,q)
    reduced_b = p+sum(selected)
    imbalance = 2*b-n
    assert 2*reduced_b-size == imbalance
    loss = q+imbalance**2//4
    fixed_runs = sum(g>0 for g in gaps)
    circular_runs = sum(original[(i+1)%n]!=(x+1)%n for i,x in enumerate(original))
    assert 2*fixed_runs <= circular_runs and size <= max(20,2*loss+1+4*fixed_runs)
    area_gain = b*(n-b)-reduced_b*(size-reduced_b)
    assert area_gain == 3*((n*n//4+4)//3-(size*size//4+4)//3)
    return sum(g>0 and z==0 for g,z in zip(gaps,small)),(n-size)//6


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    linear = 0
    for n in range(1,9):
        for p in permutations(range(n)):
            a,b,q = features(p)
            assert min(a,b)>=0 and max(a,b)<=q
            check_support(p)
            linear += 1
    rng = Random(5652147)
    empty = pairs = checks = unequal = 0
    for _ in range(700):
        m = rng.randint(3,12)
        order = list(range(m))
        while any(i==v for i,v in enumerate(order)):
            rng.shuffle(order)
        gaps = [rng.choice((0,0,3,4,6,9,12,15,21,24)) for _ in order]
        n = m+sum(gaps)
        p,v,_ = features(order)
        for width in {p+(n-m)//2,p+sum(gaps[:m//2]),max(p,min(n-v,n//2))}:
            z,k = check_case(order,gaps,width)
            unequal += check_unbalanced(order,gaps,width)
            empty += z
            pairs += k
            checks += 1
    assert empty and pairs and 2*(14*5-3)+1+4*3 == 147
    print('Linear permutations',linear,'colored charts',checks,'removed pairs of triples',pairs,
          'fixed runs reduced to a marked cut',empty)
    assert unequal and (14*5-5)+2+4 == 71 and (4*6+2-4)+2+4 == 28
    print('Charts with unequal width reductions',unequal)
