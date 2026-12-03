"""Construct lifts controlling the necessary edge traffic of wrapped four-turns."""

from fractions import Fraction
from itertools import combinations, permutations
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_intervals import check


def raw_arcs(p):
    n = len(p)
    return [(v-i) % n for i, v in enumerate(p)]


def displacements(arcs, keep):
    n = len(arcs)
    return [d if i in keep else d-n for i, d in enumerate(arcs)]


def balanced_lift(p):
    """Choose whole cycles and a consecutive segment of at most one more."""
    n = len(p)
    arcs = raw_arcs(p)
    left = n-sum(arcs)//n
    seen = set()
    cycles = []
    for i in range(n):
        if i in seen:
            continue
        cycle = []
        while i not in seen:
            seen.add(i)
            cycle.append(i)
            i = p[i]
        cycles.append(cycle)
    cycles.sort(key=lambda c: Fraction(sum(arcs[i] for i in c), len(c)))
    keep = set()
    for cycle in cycles:
        if len(cycle) <= left:
            keep.update(cycle)
            left -= len(cycle)
            continue
        if left:
            twice = cycle+cycle
            cost = sum(arcs[i] for i in cycle[:left])
            best = cost
            start = 0
            for j in range(1,len(cycle)):
                cost += arcs[twice[j+left-1]]-arcs[twice[j-1]]
                if cost < best:
                    best,start = cost,j
            keep.update(twice[start:start+left])
        break
    return displacements(arcs,keep)


def edge_loads(ds):
    n = len(ds)
    result = [0]*n
    for i,d in enumerate(ds):
        for j in range(i,i+max(0,d)):
            result[j%n] += 1
    return result


def triple_loads(ds):
    edges = edge_loads(ds)
    return tuple(sum(edges[t::3]) for t in range(3))


def minimum_load_lift(p):
    """Minimize the maximum of the three grid loads among minimum-range lifts."""
    n = len(p)
    if n%3:
        raise ValueError('The three grids require a multiple of three sites')
    arcs = raw_arcs(p)
    left = n-sum(arcs)//n
    cut = sorted(arcs)[left-1]
    keep = {i for i,v in enumerate(arcs) if v<cut}
    loads = list(triple_loads(displacements(arcs,keep)))
    ties = [i for i,v in enumerate(arcs) if v==cut]
    count = left-len(keep)
    groups = [[i for i in ties if i%3==t] for t in range(3)]
    # A tied row adds a common floor(cut/3), then extra units at zero,
    # one, or two residues. At remainder two, choosing which residue misses
    # the extra unit is equivalent to lowering its entry by one.
    res = cut%3
    for _ in range(count):
        possible = [t for t in range(3) if groups[t]]
        if res==1:
            t = min(possible,key=lambda j:loads[j])
            loads[t] += 1
        elif res==2:
            t = max(possible,key=lambda j:loads[(j+2)%3])
            loads[(t+2)%3] -= 1
        else:
            t = possible[0]
        keep.add(groups[t].pop())
    return displacements(arcs,keep)


def direct_check(p, brute=False):
    n = len(p)
    k = sum(raw_arcs(p))//n
    ds = balanced_lift(p)
    assert sum(ds)==0 and all((i+d)%n==p[i] for i,d in enumerate(ds))
    edges = edge_loads(ds)
    assert max(edges)-min(edges)<=1
    assert sum(edges)<=k*(n-k)
    assert sum(edges[j]!=edges[j-1] for j in range(n))<=2
    if n%3:
        return
    ds = minimum_load_lift(p)
    assert max(ds)-min(ds)<=n and sum(ds)==0
    assert all((i+d)%n==p[i] for i,d in enumerate(ds))
    cost = max(triple_loads(ds))
    assert cost<=(n*n//4+2)//3
    if brute:
        arcs = raw_arcs(p)
        m = sorted(arcs)[n-k-1]
        small = {i for i,d in enumerate(arcs) if d<m}
        ties = [i for i,d in enumerate(arcs) if d==m]
        assert cost==min(max(triple_loads(displacements(arcs,small|set(part))))
                         for part in combinations(ties,n-k-len(small)))


def example():
    n,b = 36,15
    rel = [12*i+(j-5)%12 for i in range(3) for j in range(12)]
    p = [(v+b)%n for v in rel]
    w = minimum_lift(p)
    ds = [v-i for i,v in enumerate(w)]
    assert max(ds)-min(ds)==24 and sum(outgoing_counts(w))==210
    assert triple_loads(ds)==(69,69,72)
    word = (24,-10,23,13,-7,12,-20,-21,-22,19,18,16,-25,-26,11,10,9,8,
            6,15,14,13,12,11,9,23,-21,-22,19,-16,-17,14,14,-18,12,-15,
            -19,22,20,20,18,-15,-16,-17,14,13,12,10,-8,-21,-23,-24,
            -18,-20,-21,27,26,25,24,-15,23,22,-9,-11,-12,19,-28,-16,
            -25,-13,10,22)
    assert len(word)==72
    check((rel,b,word[:36],word[36:]))


if __name__=='__main__':
    rng = Random(6523)
    count = 0
    for n in range(3,10):
        for p in permutations(range(n)):
            direct_check(p,brute=n<=6)
            count += 1
    for n in range(10,161):
        for j in range(35):
            p = list(range(n))
            if j%3:
                rng.shuffle(p)
            else:
                for i in range(rng.randrange(n//3+1)):
                    a = rng.randrange(n-1)
                    p[a],p[a+1] = p[a+1],p[a]
                offset = rng.randrange(n)
                p = [(x+offset)%n for x in p]
            direct_check(p,brute=n<=15)
            count += 1
    for n in range(6,121,3):
        k = n//2
        p = [(i+k)%n for i in range(n)]
        assert max(triple_loads(minimum_load_lift(p)))==(k*(n-k)+2)//3
    example()
    print(f'Verified cycle and minimum-range constructions on {count:,} inputs and the 72-turn endpoint')
