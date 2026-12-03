"""Construct and verify the nonaligned part of the unrestricted six-gap theorem."""
from collections import Counter
from itertools import permutations, product
from random import Random

from verify_six_gap_phases import arc_choices, marked_triples, minimum_phases
from wrapped4_bridge import apply_affine
from wrapped4_general import target
from wrapped4_nonaligned_routing import counts_for, execute, mirror, picture, sink_plans, unmirror
from wrapped4_sparse_offsets import grouped_uppers
from wrapped4_sparse_routing import layout


def signed(value):
    return (0,1,-1)[value%3]


def short_patterns(order, constants, joined, beta=2, store_words=False):
    """Enumerate one short cycle in physical order, including its internal gaps."""
    s = len(order)
    options = {}
    for rest in product(range(3), repeat=s-1):
        phases = (0,)+rest
        if sum(signed(phases[i+1]-phases[i]) for i in joined)>0:
            continue
        values = [(constants[i]+phases[order[i]]-phases[i])%3 for i in range(s)]
        optional = [i for i,v in enumerate(values) if v==0]
        mandatory = [i for i,v in enumerate(values) if v==3-beta]
        base = beta*len(mandatory)
        for extra in range(len(optional)+1):
            cost = base+(3-beta)*extra
            if cost>4 or cost in options:
                continue
            if store_words:
                sinks = {i:beta for i in mandatory}
                sinks.update((i,3-beta) for i in optional[:extra])
                bits = {i for i,v in enumerate(values) if v or i in sinks}
                options[cost] = phases,bits,sinks
            else:
                options[cost] = None
        if not store_words and 0 in options and (1 in options or 2 in options):
            break
    return options


def opposite_patterns(constants, beta=2, store_words=False):
    """Opposite phase differences with identical total cost in both choices."""
    states = {(0,0,0):()}
    for h in constants:
        following = {}
        for (x,cp,cm),record in states.items():
            for delta in range(3):
                for plus, rp in arc_choices(h,0,delta,beta):
                    for minus, rm in arc_choices(h,0,-delta,beta):
                        new = ((x+delta)%3,cp+rp,cm+rm)
                        if max(new[1:])<=6 and new not in following:
                            following[new] = record+((delta,plus,rp,minus,rm),) if store_words else ()
        states = following
    return {v:record for (x,v,w),record in states.items() if x==0 and v==w}


def verify_tables():
    cases = []
    for size in range(2,6):
        count = 0
        for tail in permutations(range(1,size)):
            cycle = (0,)+tail
            order = [0]*size
            for i,j in zip(cycle, cycle[1:]+(0,)):
                order[i] = j
            for mask in range(1<<(size-1)):
                joined = [i for i in range(size-1) if mask>>i&1]
                for h in product(range(3),repeat=size):
                    if any((order[i]==i+1 and h[i]!=0) or
                           (order[i+1]==i and h[i+1]!=1) for i in joined):
                        continue
                    options = short_patterns(order,h,joined)
                    assert 0 in options and (1 in options or 2 in options)
                    count += 1
        cases.append(count)
    histograms = 0
    for size in (5,6):
        for f in range(size+1):
            for z in range(size-f+1):
                h = (0,)*z+(1,)*f+(2,)*(size-f-z)
                costs = opposite_patterns(h)
                if f==1:
                    assert 2 in costs and all(any(j%3==r for j in costs) for r in range(3))
                else:
                    assert 0 in costs and all(any(j<=4 and j%3==r for j in costs) for r in range(3))
                histograms += 1
    one_counts = []
    for size in (2,3):
        count = 0
        for tail in permutations(range(1,size)):
            cycle = (0,)+tail
            order = [0]*size
            for i,j in zip(cycle,cycle[1:]+(0,)):
                order[i] = j
            for mask in range(1<<(size-1)):
                joined = [i for i in range(size-1) if mask>>i&1]
                for h in product(range(3),repeat=size):
                    if any((order[i]==i+1 and h[i]!=0) or
                           (order[i+1]==i and h[i+1]!=0) for i in joined):
                        continue
                    base = int(size==3 and h.count(2)==1)
                    costs = short_patterns(order,h,joined,1,True)
                    assert base in costs and (base+1 in costs or base+2 in costs)
                    count += 1
        one_counts.append(count)
    one_histograms = 0
    for size in (4,5,6):
        for f in range(size+1):
            for z in range(size-f+1):
                costs = opposite_patterns((0,)*z+(2,)*f+(1,)*(size-f-z),1)
                base = int(f==1)
                assert base in costs and (base+1 in costs or base+2 in costs)
                if size>=5:
                    assert all(any(j<=base+4 and j%3==r for j in costs) for r in range(3))
                one_histograms += 1
    print('Short cycle tables',cases,'opposite-phase histograms',histograms,
          'residue-one tables',one_counts,one_histograms)


def signed_plan(data,beta=2):
    model = data[3]
    circles = model['blocks']
    m = model['m']
    opts = []
    for circle in circles:
        sites = sorted(circle)
        if len(circle)<=(5 if beta==2 else 3):
            positions = {v:i for i,v in enumerate(sites)}
            order = [positions[model['tau'][v]] for v in sites]
            joined = [i for i in range(len(sites)-1) if sites[i+1]==sites[i]+1]
            h = [model['constants'][i]%3 for i in sites]
            local = short_patterns(order,h,joined,beta,True)
            choices = {}
            for cost,(phases,bits,sinks) in local.items():
                choices[cost] = (dict(zip(sites,phases)), {sites[i] for i in bits},
                                 {sites[i]:r for i,r in sinks.items()})
        else:
            h = [model['constants'][i]%3 for i in circle]
            choices = {}
            for cost,record in opposite_patterns(h,beta,True).items():
                both = []
                for direction in (1,-1):
                    phases,bits,sinks = {},set(),{}
                    z = 0
                    for i,(d,bp,rp,bm,rm) in zip(circle,record):
                        phases[i] = z
                        bit,r = (bp,rp) if direction==1 else (bm,rm)
                        if bit:
                            bits.add(i)
                        if r:
                            sinks[i] = r
                        z = (z+direction*d)%3
                    score = sum(signed(phases[(i+1)%m]-phases[i]+(i+1==m)*model['v'])
                                for i in sites if (i+1)%m in phases)
                    both.append((score,(phases,bits,sinks)))
                choices[cost] = min(both,key=lambda item:item[0])[1]
        opts.append(choices)
    totals = {0:(0,())}
    for choices in opts:
        nxt = {}
        for old,prev in totals.values():
            for j,assignment in choices.items():
                total = old+j
                if total%3 not in nxt or total<nxt[total%3][0]:
                    nxt[total%3] = total,prev+(assignment,)
        totals = nxt
    total,plans = totals[data[5]]
    colors = [0]*m
    z = [0]*m
    regular,sinks = set(),{}
    for ci,(phases,bits,tail) in enumerate(plans):
        for i,v in phases.items():
            colors[i],z[i] = ci,v
        regular.update(bits)
        sinks.update(tail)
    # Fix the free translations by conditional expectation. Edges to an
    # unassigned component still have uniform difference and expectation zero.
    shifts = {}
    for ci in range(len(circles)):
        edges = []
        for i in range(m):
            j = (i+1)%m
            x,y = colors[i],colors[j]
            if (x==ci and y in shifts) or (y==ci and x in shifts):
                edges.append((x,y,z[j]-z[i]+(j==0)*model['v']))
        def objective(v):
            return sum(signed(d+shifts.get(y,v)-shifts.get(x,v)) for x,y,d in edges)
        shifts[ci] = min(range(3),key=objective)
    phases = [(z[c[0]]+shifts[ci])%3 for ci,c in enumerate(circles)]
    assert total==sum(sinks.values())
    return regular,sinks,phases


def residue_one(p,b,data):
    model = data[3]
    for spec in sink_plans(data,b):
        regular,sinks = set(),{}
        for ci,c in enumerate(model['blocks']):
            r = spec.get(ci,0)
            size = max(j for j in range(int(bool(r)),len(c)+1) if j%3==(data[4][ci]-r)%3)
            regular.update(c[:size])
            if r:
                sinks[c[0]] = r
        supply = counts_for(data,b,regular,sinks,[0]*len(model['blocks']))
        if supply is not None:
            return execute(p,b,data,regular,sinks,supply)
    raise AssertionError('Residue-one average did not fit.')


def sort_picture(p,b,prefer_signed):
    n = len(p)
    data = picture(p,b)
    m,k = len(data[1]),len(data[3]['blocks'])
    lower = data[3]['v']
    upper = n-m-lower
    room = 3*((n*n//4+4)//3)-b*(n-b)+data[-1]
    if upper<2*m-2:
        if 14*m+(0,14,10)[upper%3]<=room:
            return (*grouped_uppers(p,b,data),'upper triples')
        return (*marked_triples(p,b,data),'four-row groups')
    if b%3==1 and upper>=2*m+2*k-2 and (lower==3*m or not prefer_signed):
        return (*residue_one(p,b,data),'residue one')
    cut = 0
    if k>1:
        owner = {i:ci for ci,c in enumerate(data[3]['blocks']) for i in c}
        index = next(i for i in range(m) if owner[i]!=owner[(i-1)%m])
        cut = data[1][index]
    if cut:
        p = [(p[(i+cut)%n]-cut)%n for i in range(n)]
        data = picture(p,b)
    methods = [minimum_phases,signed_plan]
    if prefer_signed:
        methods.reverse()
    # The two phase budgets also give the stronger dependence on intrinsic defect.
    o_bound = (4*(data[-1]//7) if b%3==2 else 2*(data[-1]//4))+8
    for method in methods:
        regular,sinks,phases = method(data,b) if method==minimum_phases else method(data,b%3)
        if 2*sum(sinks.values())>min(room,o_bound):
            continue
        supply = counts_for(data,b,regular,sinks,phases)
        assert supply is not None
        w,word = execute(p,b,data,regular,sinks,supply)
        if cut:
            w = [target(w,i-cut)+cut for i in range(n)]
            word = [((abs(v)-1+cut)%n+1)*(1 if v>0 else -1) for v in word]
        return w,word,'binary' if method==minimum_phases else 'signed'
    raise AssertionError('Neither cycle budget fit.')


def six_gap_word(p,b,prefer_signed=False):
    """Return an affine word for a feasible nonaligned chart with at least seven marks."""
    n = len(p)
    data = picture(p,b)
    m = len(data[1])
    if m<7 or min(data[2])<6 or not b%3 or not (n-b)%3 or not 0<=data[3]['v']<=n-m:
        raise ValueError('This constructor needs a feasible nonaligned six-gap chart with at least seven marks.')
    lower = data[3]['v']
    reverse = 2*lower<n-m or (2*lower==n-m and lower==3*m and (n-b)%3==1)
    pp,bb = (mirror(p),n-b) if reverse else (p,b)
    w,word,method = sort_picture(pp,bb,prefer_signed)
    if reverse:
        w,word = unmirror(w,word)
    return w,word,method


def check_words():
    rng = Random(650943)
    methods = Counter()
    for i in range(850):
        m = rng.randrange(7,19)
        order = list(range(m))
        while any(i==v for i,v in enumerate(order)):
            rng.shuffle(order)
        gaps = [6]*m
        for _ in range(rng.randrange(m+1)):
            gaps[rng.randrange(m)] += 1
        n = m+sum(gaps)
        positions = [b for b in range(m,n-m+1) if b%3 and (n-b)%3]
        b = rng.choice(positions)
        p = layout(order,gaps,b)
        w,word,method = six_gap_word(p,b,i%2==0)
        assert [v%n for v in w]==p and apply_affine(w,word)==list(range(n))
        assert len(word)<=(n*n//4+4)//3
        methods[method] += 1
    print('Arbitrary six-gap words',sum(methods.values()),dict(methods))
    first = [8,4,3,2,7,6,5,1,16,12,11,10,15,14,13,9,0]
    second = [6,0,8,10,5,4,1,2,7,3,9]
    order = first+[len(first)+v for v in second]
    b = 98
    p = layout(order,[6]*len(order),b)
    data = picture(p,b)
    assert 2*sum(minimum_phases(data,b)[1].values())==28
    assert 3*((len(p)**2//4+4)//3)-b*(len(p)-b)+data[-1]==25
    w,word,method = six_gap_word(p,b)
    assert method=='signed' and len(word)==3195 and apply_affine(w,word)==list(range(196))
    print('196-site signed word',len(word),'cap',3202)


if __name__=='__main__':
    verify_tables()
    check_words()
