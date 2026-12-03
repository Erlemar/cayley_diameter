"""Six-gap words from binary phases and from a marked row with three upper rows."""
from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts, packet_words
from wrapped4_nonaligned_routing import counts_for, execute, mirror, picture, sorting_word
from wrapped4_residue_lifts import materialize
from wrapped4_sparse_offsets import grouped_sweeps, grouped_uppers
from wrapped4_sparse_routing import layout


def arc_choices(h, x, y, beta):
    residue = (h+y-x)%3
    if residue==0:
        return ((0,0), (1,3-beta))
    return ((1,(residue-beta)%3),)


def phase_census(beta):
    """Exhaust the finite matrices of attainable sink sums up to four."""
    limit = 4
    mask = (1<<(limit+1))-1
    transitions = [[[r for _,r in arc_choices(h,x,y,beta)]
                    for x,y in product(range(2),repeat=2)] for h in range(3)]
    def extend(matrix,h):
        result = []
        for x,y in product(range(2),repeat=2):
            sums = 0
            for z in range(2):
                for r in transitions[h][2*z+y]:
                    sums |= matrix[2*x+z]<<r
            result.append(sums&mask)
        return tuple(result)
    states = {((1,0,0,1), True)}
    seen = set()
    size = 0
    while (frozenset(states),size%2) not in seen:
        seen.add((frozenset(states),size%2))
        states = {(extend(matrix,h),special and h==3-beta)
                  for matrix,special in states for h in range(3)}
        size += 1
        for matrix,special in states:
            if size<2 or (size%2 and special):
                continue
            sums = matrix[0]|matrix[3]
            assert sums&1
            assert sums&6
            if size>=4:
                assert sums&4 and sums&18
    return size


def minimum_phases(data,b):
    """Find the smallest total sink residue at the required global residue."""
    model, beta = data[3], b%3
    components = []
    for cycle in model['blocks']:
        complete = {}
        for first in range(2):
            paths = {(first,0):(0,(),())}
            for j,i in enumerate(cycle):
                next_paths = {}
                for (x,_),(total,bits,ends) in paths.items():
                    for y in ((first,) if j+1==len(cycle) else (0,1)):
                        for bit,r in arc_choices(model['constants'][i],x,y,beta):
                            cost = total+r
                            key = y,cost%3
                            if key not in next_paths or cost<next_paths[key][0]:
                                next_paths[key] = cost,bits+(bit,),ends+(r,)
                paths = next_paths
            for (_,r),(total,bits,ends) in paths.items():
                if r not in complete or total<complete[r][0]:
                    complete[r] = total,first,bits,ends
        components.append(complete)
    totals = {0:(0,())}
    for component in components:
        combined = {}
        for cost,previous in totals.values():
            for value in component.values():
                total = cost+value[0]
                if total%3 not in combined or total<combined[total%3][0]:
                    combined[total%3] = total,previous+(value,)
        totals = combined
    cost,choices = totals[data[5]]
    regular, sinks, phases = set(), {}, []
    for circle,(_,first,bits,ends) in zip(model['blocks'],choices):
        phases.append(first)
        regular.update(i for i,bit in zip(circle,bits) if bit)
        sinks.update((i,r) for i,r in zip(circle,ends) if r)
    assert cost==sum(sinks.values())
    return regular,sinks,phases


def triple_allowance(m, upper, beta):
    h,r = divmod(upper,3)
    last = ((0,8,0) if beta==1 else (0,4,-8))[r]
    return 14*m-10*h+last


def marked_triples(p,b,data):
    relative, sites, gaps, model, _, _, q = data
    m,n = len(sites),len(p)
    upper = n-m-model['v']
    assert 0<=upper<2*m-2 and min(gaps)>=6
    h,r = divmod(upper,3)
    lower = set()
    blocks = {}
    for i,(site,gap) in enumerate(zip(sites,gaps)):
        count = 3 if i<h else r if i==h else 0
        blocks[site] = 1+count
        lower.update((site+j)%n for j in range(count+1,gap+1))
    w = materialize(relative,b,lower)
    cut = (sites[0]+gaps[0]-2)%n
    code = outgoing_counts(w)
    assert all(code[(cut+j)%n]==0 for j in range(3))
    assert all(code[i]<=b-4 for i in sites)
    word = grouped_sweeps(code,cut,blocks)
    assert 3*len(word)<=b*(n-b)-q+triple_allowance(m,upper,b%3)
    return w,word


def check_small_upper():
    cases = 0
    for beta in (1,2):
        for h in range(4):
            width = max(3,h+1)
            table = packet_words(width)
            worst = 0
            for b in range(6+beta,18,3):
                for R in range(b-3):
                    excess = 0
                    for j in range(0,b,3):
                        z = tuple(min(3,max(0,v-j)) for v in [R]+[b]*h+[0]*(width-h-1))
                        excess += 3*len(table[z])-sum(z)
                    worst = max(worst,excess)
            assert worst==((14,22,14,4) if beta==1 else (14,18,6,4))[h]
    for m in range(7,40):
        for k in range(1,m//2+1):
            for t in range(k,m-k+1):
                for upper in range(2*m-2):
                    a = upper+t
                    for n in range(7*m,2*a+2*isqrt(14*m+14)+4):
                        b = n-a
                        if not b%3 or not a%3:
                            continue
                        room = 3*((n*n//4+4)//3)-a*b+m-k
                        if 14*m+(0,14,10)[upper%3]<=room:
                            continue
                        assert triple_allowance(m,upper,b%3)<=room
                        cases += 1
    return cases


def check_words():
    rng = Random(700620)
    counts = Counter()
    for i in range(1000):
        m = rng.randint(7,17)
        ranks = list(range(m))
        rng.shuffle(ranks)
        if i%3==0:
            # Two or more even cycles, allowing lengths above two.
            m += m%2
            ranks = list(range(m))
            rng.shuffle(ranks)
            left,offset = m,0
            order = [0]*m
            while left:
                size = 2*rng.randint(1,left//2)
                cycle = ranks[offset:offset+size]
                for u,v in zip(cycle,cycle[1:]+cycle[:1]):
                    order[u] = v
                offset += size
                left -= size
        else:
            order = ranks
            while any(i==v for i,v in enumerate(order)):
                rng.shuffle(order)
        gaps = [6]*m
        for _ in range(rng.randrange(m+1)):
            gaps[rng.randrange(m)] += 1
        n = m+sum(gaps)
        b = rng.randint(m,n-m)
        if not b%3 or not (n-b)%3:
            continue
        p = layout(order,gaps,b)
        data = picture(p,b)
        if 2*data[3]['v']<n-m:
            b,p = n-b,mirror(p)
            data = picture(p,b)
        lower = data[3]['v']
        upper = n-m-lower
        if upper<2*m-2:
            if 14*m+(0,14,10)[upper%3]<=3*((n*n//4+4)//3)-b*(n-b)+data[-1]:
                w,word = grouped_uppers(p,b,data)
                method = 'upper triples'
            else:
                w,word = marked_triples(p,b,data)
                method = 'marked triples'
        elif lower==3*m and 1 in (b%3,(n-b)%3):
            w,word = sorting_word(p,b)
            method = 'equal quotas'
        else:
            regular,sinks,phases = minimum_phases(data,b)
            B = sum(len(c)%2 and all(data[3]['constants'][j]%3==3-b%3 for j in c)
                    for c in data[3]['blocks'])
            assert sum(sinks.values())<=b%3*B+4
            if b*(n-b)-data[-1]+2*sum(sinks.values())>3*((n*n//4+4)//3):
                assert B
                continue
            supply = counts_for(data,b,regular,sinks,phases)
            assert supply is not None
            w,word = execute(p,b,data,regular,sinks,supply)
            method = 'binary phases'
        assert [v%n for v in w]==p and apply_affine(w,word)==list(range(n))
        assert len(word)<=(n*n//4+4)//3
        counts[method] += 1
    # Hit instances in which the sharper four-row estimate is essential.
    for m in range(7,35):
        t = m-1
        order = [(i-1)%m for i in range(m)]
        gaps = [6]*m
        for upper in range(2*m-2):
            n = 7*m
            b = n-upper-t
            if not b%3 or not (n-b)%3:
                continue
            p = layout(order,gaps,b)
            data = picture(p,b)
            room = 3*((n*n//4+4)//3)-b*(n-b)+data[-1]
            if 14*m+(0,14,10)[upper%3]<=room:
                continue
            w,word = marked_triples(p,b,data)
            assert apply_affine(w,word)==list(range(n)) and len(word)<=(n*n//4+4)//3
            counts['marked triples'] += 1
    print('Full affine word replays', sum(counts.values()), dict(counts))


if __name__=='__main__':
    print('Binary matrix closure lengths', [phase_census(beta) for beta in (1,2)])
    print('Additional small-upper parameter cases',check_small_upper())
    check_words()
