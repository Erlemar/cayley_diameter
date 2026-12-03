"""Construct the arbitrary-offset sparse bounds in an ordinary rotation chart."""
from collections import Counter
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts, packet_words, shifted
from wrapped4_layers import band_budget
from wrapped4_nonaligned_routing import mirror, picture, sorting_word as normal_word, unmirror
from wrapped4_residue_lifts import materialize
from wrapped4_sparse_routing import forest, layout, oriented_word, sorting_word as forest_word


def grouped_uppers(p, b, data):
    """Separate the three zero rows and choose runs of three upper fixed sites."""
    n = len(p)
    relative, sites, gaps, model, _, _, q = data
    m = len(sites)
    upper = n-m-model['v']
    triples = [(site+1+3*j) % n for site,gap in zip(sites,gaps) for j in range(gap//3)]
    if upper < 0 or len(triples) < 1+(upper+2)//3:
        raise ValueError("The upper quota needs one free triple beyond the upper groups.")
    lower = set(range(n))-set(sites)
    blocks = {}
    remaining = upper
    for start in triples[:-1]:
        width = min(3,remaining)
        if width:
            blocks[start] = width
            lower.difference_update((start+j) % n for j in range(width))
            remaining -= width
    assert remaining == 0
    cut = triples[-1]
    w = materialize(relative,b,lower)
    c = outgoing_counts(w)
    assert sum(c) == b*(n-b)-q and all(c[(cut+i) % n] == 0 for i in range(3))
    result = grouped_sweeps(c,cut,blocks)
    remainder = (0,14,10)[upper % 3]
    assert 3*len(result) <= sum(c)+14*m+remainder
    return w,result


def grouped_sweeps(c, cut, blocks):
    """Move the common zero packet past the specified consecutive row groups."""
    n = len(c)
    groups = []
    pos = cut+3
    while pos < cut+n:
        width = blocks.get(pos % n,1)
        heights = [c[(pos+j) % n] for j in range(width)]
        groups.append((pos,heights+[0]*max(0,3-width),packet_words(max(3,width))))
        pos += width
    assert pos == cut+n
    result = []
    for level in range(0,max(c),3):
        for start,values,words in reversed(groups):
            amounts = tuple(min(3,max(0,v-level)) for v in values)
            result.extend(shifted(words[amounts],start+level,n))
    return result


def feasible_word(p,b):
    """Return an affine sorting word and its construction for the feasible-chart theorem.

    The small-support theorems treat fewer than six marks. At central widths the
    original constructors include their own exceptional six-site packet words.
    Infeasible charts use the general two-band bound in the proof.
    """
    n = len(p)
    if not 0 < b < n or sorted(p) != list(range(n)):
        raise ValueError("Expected a permutation and an interior rotation offset.")
    if sum((v-b) % n != i for i,v in enumerate(p)) < 6:
        raise ValueError("This construction starts at six marked sites.")
    data = picture(p,b)
    m = len(data[1])
    matching = all(len(c)==2 for c in data[3]['blocks'])
    if min(data[2]) < (6 if matching else 7):
        raise ValueError("Insufficient fixed sites between consecutive marks.")
    low = data[3]['v']
    if not 0 <= low <= n-m:
        raise ValueError("This rotation has no ordinary bounded lift.")
    if abs(n-2*b) <= 3:
        for rev,pp,bb in ((False,p,b),(True,mirror(p),n-b)):
            if bb % 3 == 0:
                w,word,_,_ = forest_word(pp,bb)
                return (*unmirror(w,word),'central') if rev else (w,word,'central')
        w,word = normal_word(p,b)
        return w,word,'central'

    rev = 2*low < n-m
    pp,bb = (mirror(p),n-b) if rev else (p,b)
    if rev:
        data = picture(pp,bb)
    upper = n-m-data[3]['v']
    k = len(data[3]['blocks'])
    if upper < 2*m-2:
        w,word = grouped_uppers(pp,bb,data)
        method = 'upper triples'
    elif bb % 3:
        w,word = normal_word(pp,bb)
        method = 'marked transfers'
    elif upper >= 2*m+k-2:
        w,word,_,_ = forest_word(pp,bb)
        method = 'forest'
    else:
        # The width imbalance pays for one sink on every charged cycle.
        sinks = {cycle[0]:r for cycle,r in zip(data[3]['blocks'],data[4]) if r}
        plan = forest(pp,bb,0,({},sinks))
        w,word,_,_ = oriented_word(pp,bb,plan)
        method = 'independent sinks'
    if rev:
        w,word = unmirror(w,word)
    assert len(word) <= (n*n//4+4)//3
    return w,word,method


def verify():
    table = packet_words()
    for beta in range(3):
        for size in range(1,4):
            excess = 3*len(table[(beta,)*size+(0,)*(3-size)])-beta*size
            assert excess <= (0,14,10,0)[size]

    # Evaluate the inequalities at the worst possible circumference and winding.
    for m in range(6,501):
        for spacing in (6,7):
            if spacing==6 and m%2:
                continue
            n = (spacing+1)*m
            wind = m//2 if spacing==6 else m-1
            for upper in range(2*m-2):
                a = wind+upper
                q = (m+1)//2
                excess = 14*m+(0,14,10)[upper%3]
                assert n*n//4-a*(n-a)+2+q >= excess

    rng = Random(411927)
    methods = Counter()
    infeasible = 0
    irregular = 0
    for _ in range(300):
        m = rng.randint(4,14)
        n = rng.randint(5*m+6,8*m+12)
        order = list(range(m))
        while any(i==v for i,v in enumerate(order)):
            rng.shuffle(order)
        gaps = [0]*m
        for _ in range(n-m):
            gaps[rng.randrange(m)] += 1
        b = rng.randint(m,n-m)
        p = layout(order,gaps,b)
        data = picture(p,b)
        if 2*data[3]['v'] < n-m:
            p,b = mirror(p),n-b
            data = picture(p,b)
        w,word = grouped_uppers(p,b,data)
        assert [v%n for v in w] == p and apply_affine(w,word)==list(range(n))
        irregular += 1
    for j in range(1100):
        matching = j%2==0
        m = 2*rng.randint(3,6) if matching else rng.randint(6,11)
        if matching:
            s = list(range(m))
            rng.shuffle(s)
            order = list(s)
            for u,v in zip(s[::2],s[1::2]):
                order[u],order[v] = v,u
        else:
            order = list(range(m))
            while any(i==v for i,v in enumerate(order)):
                rng.shuffle(order)
        gaps = [rng.randrange(6 if matching else 7,11) for _ in range(m)]
        n = sum(gaps)+m
        b = rng.choice((rng.randrange(1,n), max(1,3*m+rng.randint(-4,4)),
                        max(1,2*m+rng.randint(-4,4)), rng.randrange(1,m)))
        p = layout(order,gaps,b)
        data = picture(p,b)
        if not 0 <= data[3]['v'] <= n-m:
            shorter = min(b,n-b)
            tail = n*((m-shorter)**2//4)//m
            delta = shorter*(n-shorter)-data[-1]+2*tail
            assert delta+band_budget(shorter)+band_budget(n-shorter) <= 3*((n*n//4+4)//3)
            infeasible += 1
            continue
        w,word,method = feasible_word(p,b)
        assert [v%n for v in w] == p and apply_affine(w,word)==list(range(n))
        assert len(word) <= (n*n//4+4)//3
        methods[method] += 1
    print(f"Replayed {irregular} arbitrary-gap words and {sum(methods.values())} sparse affine words, {dict(methods)}. "
          f"Checked {infeasible} infeasible-chart seam bounds.")


if __name__=='__main__':
    verify()
