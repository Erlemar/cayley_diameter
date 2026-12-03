"""Prove the finite parameter bounds and replay the aligned-width constructions."""
from collections import Counter
from math import isqrt
from random import Random
import sys

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts
from wrapped4_nonaligned_routing import picture
from wrapped4_residue_lifts import materialize
from wrapped4_sparse_offsets import grouped_sweeps
from wrapped4_sparse_routing import choose_phases, layout, oriented_word, sorting_word


def header_allowance(m, upper):
    return 4*m + 4*max(0, 2*m-upper) + 2*max(0, m-upper)


def choices(m, k, t, a, b, q):
    """Return sufficient parameter tests for this orientation and width."""
    if b % 3:
        return
    n = a+b
    area = 3*((n*n//4+4)//3)-a*b
    lower, upper = b+t-m, a-t
    full = 3*k//4
    for e in range(full, -1, -1):
        v = k-e
        least_upper = 2*m+3*e//2-(v if v>=2 else 0)
        if lower>2*m+e and upper>=least_upper-2 and 3+6*(full-e)<=area:
            yield 'forest', e
            break
    if lower>=3 and header_allowance(m, upper)<=q+area:
        yield 'headers', 0
    capacity = max(k, (m-k+1)//2)
    for c in range(k, capacity+1):
        if 4*c>q+area:
            break
        saving = c if c>=2 else 0
        if lower>2*m-saving and upper>=2*m-2:
            yield 'lower path quota', c
            break
        if lower>2*m and upper>=2*m-saving-2:
            yield 'upper path quota', c
            break


def finite_parameters():
    counts = Counter()
    for m in range(7, 60):
        for k in range(1, m//2+1):
            q = m-k
            radius = isqrt(14*m+14)
            for x in range(1, radius+2):
                w = 3*m-x
                for n in range(6*m, 2*w+2*radius+4):
                    if n*n//4-w*(n-w)+2+q>=14*m+14:
                        continue
                    if w%3 and (n-w)%3:
                        continue
                    for t in range(k, m-k+1):
                        option = next(choices(m,k,t,n-w,w,q), None)
                        if option is None:
                            option = next(choices(m,k,m-t,w,n-w,q), None)
                        assert option is not None, (m,k,t,n,w)
                        counts[option[0]] += 1
    print('Parameter tuples', sum(counts.values()), dict(counts))


def header_word(p, b, data):
    relative, sites, gaps, model, _, _, q = data
    n, m = len(p), len(sites)
    upper = n-m-model['v']
    reserve = max(range(m), key=gaps.__getitem__)
    assert gaps[reserve]>=5 and model['v']>=3 and b%3==0
    headers = [0]*m
    left = upper
    for _ in range(2):
        for i in range(min(m, left)):
            headers[i] += 1
        left = max(0, left-m)
    lower_sites = set()
    blocks = {}
    for i,(site,g,h) in enumerate(zip(sites,gaps,headers)):
        room = g-h-3*(i==reserve)
        extra = min(left,room)
        left -= extra
        lower_sites.update((site+j)%n for j in range(h+extra+1,g+1))
        blocks[site] = h+1
    assert left==0 and len(lower_sites)==model['v']
    cut = (sites[reserve]+gaps[reserve]-2)%n
    w = materialize(relative,b,lower_sites)
    code = outgoing_counts(w)
    assert all(code[(cut+i)%n]==0 for i in range(3))
    word = grouped_sweeps(code,cut,blocks)
    assert 3*len(word)<=b*(n-b)-q+header_allowance(m,upper)
    return w,word


def path_word(p, b, data, count, minimize_lower):
    relative, sites, gaps, model, _, _, q = data
    m, circles = len(sites), model['blocks']
    extra = count-len(circles)
    colors = [-1]*m
    phases = [0]*m
    ends = set()
    for circle in circles:
        add = min(extra, len(circle)//2-1)
        extra -= add
        start = 0
        for j in range(add+1):
            end = start+2 if j<add else len(circle)
            path = circle[start:end]
            color = len(ends)
            for site in path:
                colors[site] = color
            for site, nxt in zip(path, path[1:]):
                phases[nxt] = (phases[site]-model['constants'][site])%3
            ends.add(path[-1])
            start = end
    assert extra==0 and len(ends)==count and min(colors)>=0
    low = model['v']
    lam = [(y-x)%3 for x,y in zip(phases,phases[1:]+[phases[0]+low])]
    lam = choose_phases(gaps,lam,colors,{},ends,minimize_lower=minimize_lower)
    phases = [0]
    for r in lam[:-1]:
        phases.append((phases[-1]+r)%3)
    residues = [(h+phases[j]-phases[i])%3
                for i,(h,j) in enumerate(zip(model['constants'],model['tau']))]
    assert all(not r or i in ends for i,r in enumerate(residues))
    sinks = {i:residues[i] for i in ends}
    result = oriented_word(p,b,(relative,sites,low,q,{},sinks,lam))
    assert result is not None
    return result[:2]


def check_words():
    counts = Counter()
    rng = Random(720753)
    for sample in range(1000):
        m = rng.randint(7,19)
        sites = list(range(m))
        rng.shuffle(sites)
        if sample%3==0:
            sizes = [2]*(m//2)
            sizes[0] += m%2
        elif sample%3==1:
            sizes = [m]
        else:
            sizes = []
            left = m
            while left:
                size = rng.choice([j for j in range(2,left+1) if left-j!=1])
                sizes.append(size)
                left -= size
        order = [-1]*m
        offset = 0
        for size in sizes:
            cycle = sites[offset:offset+size]
            for i,j in zip(cycle,cycle[1:]+cycle[:1]):
                order[i] = j
            offset += size
        gaps = [4]*m
        for _ in range(rng.randint(m,2*m)):
            gaps[rng.randrange(m)] += 1
        n = m+sum(gaps)
        b = rng.randrange(1,n//3)*3
        p = layout(order,gaps,b)
        data = picture(p,b)
        k = len(sizes)
        t = data[3]['v']-b+m
        if not 0<=data[3]['v']<=n-m:
            continue
        for method, v in choices(m,k,t,n-b,b,data[-1]):
            if method=='forest':
                w,word,_,_ = sorting_word(p,b,edge_limit=v)
                method = 'full forest' if v==3*k//4 else 'trimmed forest'
            elif method=='headers':
                w,word = header_word(p,b,data)
            else:
                w,word = path_word(p,b,data,v,method=='lower path quota')
            assert [x%n for x in w]==p and apply_affine(w,word)==list(range(n))
            assert len(word)<=(n*n//4+4)//3
            counts[method] += 1
    assert len(counts)==5
    print('Replayed affine words', sum(counts.values()), dict(counts))


if __name__=='__main__':
    if sys.argv[1:]!=['words']:
        finite_parameters()
    if sys.argv[1:]!=['parameters']:
        check_words()
