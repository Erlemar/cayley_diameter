"""Verify sharp physical words for sparse perturbations of an interior rotation."""
import gzip
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
from random import Random

from wrapped4_four_mark import lookup
from wrapped4_general import shifted, undo
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_one_chord import conjugate
from wrapped4_rotation_words import parity_bound
from wrapped4_single_site import turn


def deficit(t):
    return (sum(abs(i-v) for i,v in enumerate(t))
            -sum(v>w for i,v in enumerate(t) for w in t[i+1:]))


def transforms(t, gaps, a, b):
    m = len(t)
    rev = tuple((-t[-i % m]) % m for i in range(m))
    inverse = tuple(t.index(i) for i in range(m))
    invrev = tuple(rev.index(i) for i in range(m))
    rg = tuple(reversed(gaps))
    for u, g, x, y in ((t,gaps,a,b), (inverse,gaps,b,a), (rev,rg,b,a), (invrev,rg,a,b)):
        for h in range(m):
            yield (tuple((u[(i+h) % m]-h) % m for i in range(m)),
                   g[h:]+g[:h],x,y)


def physical_check(n, b, labels, letters):
    p = [(v+b) % n for v in labels]
    original = list(p)
    for v in letters:
        assert 1 <= abs(v) <= n
        turn(p,abs(v)-1,4,1 if v>0 else -1)
    assert p == list(range(n))
    assert all(right and left for right,left in supported_gaps(original,b,letters))


@cache
def bank():
    registry = defaultdict(set)
    raw = defaultdict(list)
    count = 0
    path = Path(__file__).with_name("small_support_geodesics.txt.gz")
    with gzip.open(path,"rt") as fp:
        for line in fp:
            size, offset, symbols, *letters = line.split()
            n, b = int(size), int(offset)
            labels = tuple(int(v,36) for v in symbols)
            assert sorted(labels) == list(range(n))
            moves = tuple(map(int,letters))
            physical_check(n,b,labels,moves)
            sites = [i for i,v in enumerate(labels) if i!=v]
            t = tuple(sites.index(labels[i]) for i in sites)
            g = tuple((sites[(j+1) % len(sites)]-i-1) % n for j,i in enumerate(sites))
            assert len(t) in (3,4) and len(moves) == parity_bound(b*(n-b)-deficit(t))
            raw[t,tuple(z % 3 for z in g),(n-b) % 3,b % 3].append((g,n-b,b,labels,moves))
            for v, gg, x, y in transforms(t,g,n-b,b):
                registry[v,tuple(z % 3 for z in gg),x % 3,y % 3].add((gg,x,y))
            count += 1
    return registry,count,raw


def covered(t, gaps, a, b):
    key = t,tuple(v % 3 for v in gaps),a % 3,b % 3
    return any(x<=a and y<=b and all(u<=v for u,v in zip(gg,gaps))
               for gg,x,y in bank()[0].get(key,()))


def shape(p, b):
    n = len(p)
    labels = [(v-b) % n for v in p]
    sites = [i for i,v in enumerate(labels) if i!=v]
    t = tuple(sites.index(labels[i]) for i in sites)
    g = tuple((sites[(j+1) % len(sites)]-i-1) % n for j,i in enumerate(sites))
    return t,g


zigzags = ((1,3,0,2),(2,0,3,1))
other_four_cycles = ((2,3,1,0),(3,2,0,1))


def obstructed(t, gaps, a, b):
    """Precisely the four-mark shapes unable to attain the adjacent parity bound."""
    if len(t)!=4 or (a*b)%3:
        return False
    first = (gaps.index(max(gaps))+1) % 4
    internal = (gaps[first:]+gaps[:first])[:3]
    if sum(internal)>1:
        return False
    local = tuple((t[(first+i)%4]-first)%4 for i in range(4))
    both = a%3==b%3==0
    if not any(internal):
        return local in zigzags or (both and local in other_four_cycles)
    return both and local in zigzags and internal[1]==0


def rank_test(order, colors):
    """Necessary rank-matrix condition with at most one equal-color crossing."""
    positive = [i for i,c in enumerate(colors) if c]
    negative = [i for i,c in enumerate(colors) if not c]
    p_end = sorted(order[i] for i in positive)
    n_end = sorted(order[i] for i in negative)
    missing = Counter((i%3,j%3) for i,x in enumerate(positive) for j,y in enumerate(negative)
                      if y<x and p_end[i]<n_end[j])
    same = [(c,i) for c,seq in enumerate((negative,positive)) for i,x in enumerate(seq)
            for y in seq[i+1:] if order[x]>order[y]]
    if len(same)>1:
        raise ValueError("This small certificate treats at most one equal-color crossing.")
    possibilities = [Counter()]
    if same:
        possibilities = []
        color,pivot = same[0]
        for other, before in product(range(3),repeat=2):
            extra = Counter()
            for j in range(2):
                x,y = (pivot+int(j>=before))%3,(other+j)%3
                extra[(x,y) if color else (y,x)] += 1
            possibilities.append(extra)
    for extra in possibilities:
        matrix = missing+extra
        if all(matrix[i,j]+matrix[0,0]==matrix[i,0]+matrix[0,j]
               for i,j in product(range(3),repeat=2)):
            return True
    return False


def check_obstructions():
    assignments = 0
    for t in zigzags+other_four_cycles:
        for hole in (None,1,3):
            if hole is not None and t not in zigzags:
                continue
            size = 4+int(hole is not None)
            sites = [i for i in range(size) if i!=hole]
            order = list(range(size))
            for i,v in enumerate(t):
                order[sites[i]]=sites[v]
            for free in range(1+int(hole is not None)):
                colors = [int(v<i) if v!=i else free for i,v in enumerate(order)]
                assert not rank_test(order,colors)
                assignments += 1
    assert assignments==12
    return assignments


def grow_to(p, b, gaps, source, right_overrun=0):
    gg, a0, b0, rel, moves = source
    n, s = len(p), a0+b0
    seed = [(v+b0) % s for v in rel]
    cuts = supported_gaps(seed,b0,moves,right_overrun)
    packets = []
    left = (b-b0)//3
    for j,(right_cuts,left_cuts) in enumerate(cuts):
        number = (gaps[j]-gg[j])//3
        take = min(left,number)
        if take:
            packets.extend([(left_cuts[0],-1)]*take)
        if number>take:
            packets.extend([(right_cuts[0],1)]*(number-take))
        left -= take
    assert left==0
    grown = inflated_permutation(seed,b0,packets)
    delta = next(j for j in range(n) if conjugate(grown,j)==p)
    return list(shifted(inflate_word(s,b0,moves,packets),delta,n))


def geodesic(p, b):
    """Return an attained parity lower bound for a supported three- or four-site shape."""
    n = len(p)
    if sorted(p)!=list(range(n)) or not 0<=b<n:
        raise ValueError("Expected a permutation and a physical offset.")
    for inv, mirror in product((False,True),repeat=2):
        q = [p.index(i) for i in range(n)] if inv else list(p)
        if mirror:
            q = [-q[-i % n] % n for i in range(n)]
        y = -b % n if inv != mirror else b
        t, g = shape(q,y)
        if len(t) not in (3,4):
            raise ValueError("Expected three or four changed sites.")
        for h in range(len(t)):
            v = tuple((t[(i+h) % len(t)]-h) % len(t) for i in range(len(t)))
            gg = g[h:]+g[:h]
            key = v,tuple(z % 3 for z in gg),(n-y) % 3,y % 3
            for seed in bank()[2].get(key,()):
                base,x0,y0,_,_ = seed
                if x0<=n-y and y0<=y and all(i<=j for i,j in zip(base,gg)):
                    word = grow_to(q,y,gg,seed)
                    if mirror:
                        word = [-(1 if z>0 else -1)*(1+(-abs(z)-2) % n) for z in word]
                    return undo(word) if inv else word
    return None


def four_site_bound(p, b):
    """A word of length at most ceil((b*(n-b)+2)/3) on the four-site family."""
    n = len(p)
    t, g = shape(p,b)
    if not 2<=len(t)<=4 or min(b,n-b)<6:
        raise ValueError("Expected two to four changed sites and band widths at least six.")
    a0, b0 = 6+(n-b) % 3, 6+b % 3
    s = a0+b0
    gg = [v % 3 for v in g]
    keep = (s-len(g)-sum(gg))//3
    for i,v in enumerate(g):
        use = min(keep,v//3)
        gg[i] += 3*use
        keep -= use
    assert keep==0
    sites = [0]
    for v in gg[:-1]:
        sites.append(sites[-1]+v+1)
    rel = list(range(s))
    for i,v in enumerate(t):
        rel[sites[i]] = sites[v]
    moves = lookup("B",rel,b0)
    word = grow_to(list(p),b,g,(gg,a0,b0,rel,moves))
    assert len(word)<=(b*(n-b)+4)//3
    return word


def shortest(p, b):
    """Shortest physical word when at most four sites differ from an interior rotation."""
    from wrapped4_one_chord import shortest_word
    from wrapped4_rotation_words import rotation_word
    n = len(p)
    if sorted(p)!=list(range(n)) or not 0<=b<n or min(b,n-b)<6:
        raise ValueError("Expected a labeled permutation and both widths at least six.")
    sites = [i for i,v in enumerate(p) if (v-b)%n!=i]
    if not sites:
        return rotation_word(n,b)
    if len(sites)==2:
        return shortest_word(n,b,*sites)
    if len(sites)>4:
        raise ValueError("More than four sites differ from the rotation.")
    t,g = shape(p,b)
    extra = 2*int(obstructed(t,g,n-b,b))
    word = four_site_bound(p,b) if extra else geodesic(p,b)
    assert word is not None and len(word)==parity_bound(b*(n-b)-deficit(t))+extra
    return word


def distance_counts(n, b):
    """Exact distance distribution over all changes on at most four sites."""
    a = n-b
    if min(a,b)<6:
        raise ValueError("Both rotation widths must be at least six.")
    area = a*b
    exceptions = 8*n if a%3==b%3==0 else 2*n if area%3==0 else 0
    total = Counter()
    for q,count in ((0,1),(1,comb(n,2)),(2,2*comb(n,3)+2*comb(n,4)),
                    (3,6*comb(n,4)-exceptions),(4,comb(n,4))):
        total[parity_bound(area-q)] += count
    if exceptions:
        total[parity_bound(area-3)+2] += exceptions
    return total


def verify():
    counts = Counter()
    check_obstructions()
    for n in range(12,20):
        for b in range(6,n-5):
            observed = Counter({parity_bound(b*(n-b)):1})
            for m in (2,3,4):
                for s in combinations(range(n),m):
                    g = tuple((s[(j+1)%m]-i-1)%n for j,i in enumerate(s))
                    for t in permutations(range(m)):
                        if any(i==v for i,v in enumerate(t)):
                            continue
                        d = parity_bound(b*(n-b)-deficit(t))+2*int(obstructed(t,g,n-b,b))
                        observed[d] += 1
            assert observed==distance_counts(n,b)
    for m, widths in ((3,range(5,8)),(4,range(6,9))):
        for a,b in product(widths,repeat=2):
            n = a+b
            for t in permutations(range(m)):
                if any(i==v for i,v in enumerate(t)):
                    continue
                for rest in combinations(range(1,n),m-1):
                    s = (0,)+rest
                    g = tuple((s[(j+1) % m]-i-1) % n for j,i in enumerate(s))
                    has_word = covered(t,g,a,b)
                    assert has_word != obstructed(t,g,a,b)
                    if has_word:
                        counts[m,"exact"] += 1
                    else:
                        assert m==4 and deficit(t)==3 and a*b % 3==0
                        assert t not in ((1,2,3,0),(3,0,1,2))
                        assert sum(v>0 for v in g)<=2
                        counts[m,"exception"] += 1
    # Exhaust all adjacent-distance-decreasing paths for the twelve-site example.
    n = 12
    root = bytes(range(n))
    generators = []
    for i in range(n):
        for sign in (1,-1):
            p = list(root)
            turn(p,i,4,sign)
            generators.append(bytes.maketrans(root,bytes(p)))
    target = bytes((v+6) % n for v in (1,3,0,2,4,5,6,7,8,9,10,11))
    # For target length eleven all moves must remove three adjacent inversions.
    from wrapped4_general import minimum_lift, outgoing_counts
    @cache
    def minimum(p):
        return sum(outgoing_counts(minimum_lift(p)))
    todo = {target}
    for depth in range(11,0,-1):
        # Left multiplication by any generator is allowed. In the Cayley
        # word metric both left and right multiplication give valid descent.
        todo = {q for p in todo for tr in generators
                if minimum(q := p.translate(tr)) == 3*(depth-1)}
    assert not todo
    # Exercise all support sizes through the public shortest-word constructor.
    for labels in (list(range(14)),[0,1,10,3,4,5,6,7,8,9,2,11,12,13]):
        p=[(v+7)%14 for v in labels]
        for v in shortest(p,7):
            turn(p,abs(v)-1,4,1 if v>0 else -1)
        assert p==list(range(14))
    rng = Random(43912)
    for i in range(500):
        m = 3+i%2
        a,b = rng.randint(6,24),rng.randint(6,24)
        n = a+b
        s = sorted(rng.sample(range(n),m))
        t = rng.choice([v for v in permutations(range(m)) if all(j!=u for j,u in enumerate(v))])
        rel = list(range(n))
        for j,v in enumerate(t):
            rel[s[j]] = s[v]
        p = [(v+b) % n for v in rel]
        words = [four_site_bound(p,b),shortest(p,b)]
        for w in words:
            test = list(p)
            for v in w:
                turn(test,abs(v)-1,4,1 if v>0 else -1)
            assert test==list(range(n))
    print(f"Replayed {bank()[1]} growth seeds and 500 enlarged inputs. Reduced cases {dict(counts)}.")


if __name__ == "__main__":
    verify()
