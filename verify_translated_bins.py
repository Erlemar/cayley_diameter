"""Check arbitrary translations of twelve-site bins, the area formula, and the offset prices."""
from itertools import combinations_with_replacement
from math import comb
from random import Random
from verify_triple_tiles import turn
from verify_weighted_bins import arc_data
from wrapped4_general import shifted, undo
from wrapped4_runs import rectangle

# Nonwrapping two-part distances at offsets 6,5,...,0. Inversion supplies the opposite direction.
PROFILES = (
    (13,12,13,14,13,12,11), (13,12,13,12,11,10,13), (13,12,11,12,13,14,17),
    (13,10,13,14,15,18,19), (12,13,14,13,14,13,12), (12,13,12,13,14,15,18),
    (12,11,14,15,16,19,22), (11,12,13,16,17,18,23), (11,12,13,14,15,20,23),
    (11,10,11,12,17,20,21), (10,13,14,15,18,19,22),
)


def price_table():
    maxima = [[0]+[1000]*12]
    for k in range(1,5):
        row = [-1000]*13
        for types in combinations_with_replacement(range(len(PROFILES)),k):
            cost = {(0,0):0}
            for i in types:
                new = {}
                for (u,a),value in cost.items():
                    for j,local in enumerate(PROFILES[i]):
                        t = u+j
                        used = a+int(j%3!=0)
                        if t<=12 and used<=1:
                            key = t,used
                            charge = value+3*local-36+j*j
                            new[key] = min(new.get(key,1000),charge)
                cost = new
            for j in range(13):
                row[j] = max(row[j],min(cost.get((j,a),1000) for a in (0,1)))
        maxima.append(row)
    return maxima


def guaranteed_matching(m,p,h):
    edges = p*(m-p)-(m+h)//2
    for k in range(m//2+1):
        upper = k*(m-1) if m>=2*k+2 else comb(m,2)
        if upper>=edges:
            return k
    raise AssertionError('inconsistent crossing count')


def verify_parameters():
    M = price_table()
    assert M[4][6]==36
    def excess(m,p,h,f,b):
        used = abs(b-12*p-6*f)
        v = abs(b-6*(m+f))
        nu = guaranteed_matching(m,p,h)
        best = 100000
        for a in range(max(0,(used-12+5)//6),min(f,used//6)+1):
            for k in range(min(4,f-a)+1):
                s = min(max(1,m),f-a-k)
                cost = 3*(s-m)+69*a+M[k][used-6*a]-72*h-v*v-3*nu
                best = min(best,cost)
        return best
    cases = 0
    for m in range(5,26):
        for p in range(m+1):
            for h in range(abs(m-2*p),min(m-2,6)+1,2):
                for f in range(41):
                    for step in range(-11,12):
                        if step%6==0:
                            continue
                        b = 6*(m+f)+step
                        if 12*p<=b<=12*(p+f):
                            assert excess(m,p,h,f,b)<=3, (m,p,h,f,b)
                            cases += 1
    print('Certified',cases,'remaining parameter choices on five through 25 moving bins')
    remaining = set()
    for m in (2,3,4):
        for p in range(m+1):
            for h in range(abs(m-2*p),m-1,2):
                for f in range(41):
                    for step in range(-11,12):
                        if step%6 == 0:
                            continue
                        b = 6*(m+f)+step
                        if not 12*p<=b<=12*(p+f):
                            continue
                        v = abs(step)
                        if h==0 and (v==2 or (v==3 and f>=2)):
                            continue
                        if excess(m,p,h,f,b)>3:
                            remaining.add((m,h,f,v))
    assert remaining=={(2,0,1,3),(2,0,1,4),(2,0,1,5),(3,1,2,5),(4,0,1,5),(4,2,3,5)}
    print('Recovered exactly six exceptional tuples on two through four movers')
    return M


def symbolic_route(pi,weights,offsets):
    source,identity,want = [],[],set()
    sizes = {}
    for i,j in enumerate(pi):
        w,e = weights[i],offsets[i]
        assert weights[j]==w and (i==j or e==0)
        if i==j and 0<e<w:
            low,high = (i,0),(i,1)
            identity.extend((low,high))
            source.extend((high,low))
            sizes[low],sizes[high] = w-e,e
            want.add(high)
        else:
            identity.append((i,0))
            source.append((j,0))
            sizes[i,0] = w
            if i<j or e:
                want.add((j,0))
    b = sum(sizes[v] for v in want)
    front = [v for v in identity if v in want]
    back = [v for v in source if v not in want]
    pairs = []
    words = []
    for order,desired in ((source,front),(identity,back)):
        current = order[:]
        word = []
        at = 0
        for v in desired:
            idx = current.index(v)
            for prev in current[:idx]:
                pairs.append((prev,v))
            d = sum(sizes[y] for y in current[:idx])
            if d:
                assert (d*sizes[v])%3==0
                word.extend(rectangle(d,sizes[v],at))
            at += sizes[v]
            current.pop(idx)
        words.append(word)
    n = sum(weights)
    fine = words[0]+list(shifted(undo(words[1]),b,n))
    start = 0
    labels = {}
    for v in identity:
        labels[v] = range(start,start+sizes[v])
        start += sizes[v]
    x = [(j+b)%n for v in source for j in labels[v]]
    for m in fine:
        turn(x,m,True)
    assert x==list(range(n))
    pos,_,levels,crossings = arc_data(pi,weights)
    movers = {i for i,j in enumerate(pi) if i!=j}
    z = sum(weights[i]*weights[j] for i,j in crossings)
    twice = sum(weights[i]**2 for i in movers)+sum(weights[i]**2 for i in levels)+2*z
    assert 6*len(fine)==2*b*(n-b)-twice-2*sum(e*(w-e) for e,w in zip(offsets,weights))
    p = len(pos)
    e = [(a[0],c[0]) for a,c in pairs if a[0] in movers and c[0] in movers]
    assert len({tuple(sorted(pair)) for pair in e})==len(e)
    assert len(e)==p*(len(movers)-p)-(len(movers)+len(levels))//2-len(crossings)
    return len(fine)


def verify_words():
    rng = Random(22112026)
    work = 0
    for r in range(2,14):
        for _ in range(24):
            order = list(range(r))
            movable = rng.sample(range(r),rng.randrange(r))
            shuffled = movable[:]
            rng.shuffle(shuffled)
            for i,j in zip(movable,shuffled):
                order[i]=j
            fixed = [i for i,j in enumerate(order) if i==j]
            w = [12]*r
            e = [rng.randrange(5)*3 if i in fixed else 0 for i in range(r)]
            unusual = rng.choice(fixed)
            e[unusual] = rng.choice((1,2,4,5,7,8,10,11))
            work += symbolic_route(order,w,e)
    print('Replayed 288 routing words with',work,'physical turns')


if __name__=='__main__':
    verify_parameters()
    verify_words()
