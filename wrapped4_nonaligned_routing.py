"""Sort sparse perturbations when neither rotation width is a multiple of three."""

from itertools import chain, combinations, permutations, product
from random import Random

from dataset.codex.full_goal.binary_front import frozen_phase_routing
from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts
from wrapped4_residue_lifts import materialize, relative_data
from wrapped4_sparse_cores import core_sort
from wrapped4_sparse_routing import layout


def picture(p,b):
    relative,sites,compact,low = relative_data(p,b)
    n,m = len(p),len(sites)
    t = sum(v-i for i,v in enumerate(compact))//m
    gaps = [(sites[(i+1) % m]-v-1) % n for i,v in enumerate(sites)]
    seen = set()
    cycles = []
    demands = []
    intrinsic = outgoing_counts(compact)
    defect = 0
    for i in range(m):
        if i in seen:
            continue
        cycle = []
        while i not in seen:
            seen.add(i)
            cycle.append(i)
            i = compact[i] % m
        u = sum(compact[j]-j for j in cycle)//m
        q = (m-t)*u-sum(intrinsic[j] for j in cycle)
        defect += q
        demands.append((b*u-q) % 3)
        cycles.append(cycle)
    residue = (b*(n-b)-defect) % 3
    model = dict(m=m,tau=[v % m for v in compact],v=low,blocks=cycles,
                 constants=[h+(v//m)*low for h,v in zip(intrinsic,compact)])
    return relative,sites,gaps,model,demands,residue,defect


def sink_plans(data,b):
    _,_,_,model,demands,rho,_ = data
    if not rho:
        return [{}]
    blocks = model['blocks']
    beta = b % 3
    singles = [{i:rho} for i,group in enumerate(blocks)
               if any(j % 3 == beta*(demands[i]-rho) % 3 for j in range(1,len(group)+1))]
    if singles:
        return singles
    return [{i:3-rho,j:3-rho} for i,j in combinations(range(len(blocks)),2)]


def choice(cycles,demands,spec,beta,rng):
    regular = set()
    sinks = {}
    for i,cycle in enumerate(cycles):
        r = spec.get(i,0)
        counts = [j for j in range(int(bool(r)),len(cycle)+1)
                  if j % 3 == beta*(demands[i]-r) % 3]
        selected = rng.sample(cycle,rng.choice(counts))
        regular.update(selected)
        if r:
            sinks[rng.choice(selected)] = r
    return regular,sinks,[rng.randrange(3) for _ in cycles]


def all_choices(cycles,demands,spec,beta):
    """Finite exhaustive fallback for every source assignment allowed by the proof."""
    def traverse(i,regular,sinks,phases):
        if i == len(cycles):
            yield regular,sinks,phases
            return
        r = spec.get(i,0)
        for j in range(int(bool(r)),len(cycles[i])+1):
            if j % 3 != beta*(demands[i]-r) % 3:
                continue
            for subset in combinations(cycles[i],j):
                for sink in subset if r else (None,):
                    tails = {**sinks,sink:r} if r else sinks
                    for h in range(3 if i else 1):
                        yield from traverse(i+1,regular|set(subset),tails,phases+[h])
    yield from traverse(0,set(),{},[])


def binary_choices(data,spec,beta):
    """Solve each cycle's two-valued prefix-potential constraints."""
    model = data[3]
    cycles = model['blocks']
    items = list(spec)
    for marked in product(*(cycles[i] for i in items)):
        sinks = {site:spec[i] for site,i in zip(marked,items)}
        options = []
        for cycle in cycles:
            solutions = []
            for first in (0,1):
                paths = {first:((first,),frozenset())}
                for ordinal,i in enumerate(cycle):
                    updated = {}
                    for current,(bits,ones) in paths.items():
                        for nxt in ((first,) if ordinal+1==len(cycle) else (0,1)):
                            r = (model['constants'][i]+nxt-current-sinks.get(i,0)) % 3
                            if r not in (0,beta) or (i in sinks and not r):
                                continue
                            path = (bits+(nxt,),ones|{i} if r else ones)
                            if len(cycle)==2 and ordinal==1:
                                solutions.append((path[1],first))
                            updated.setdefault(nxt,path)
                    paths = updated
                if paths and len(cycle)!=2:
                    solutions.append((paths[first][1],first))
            if not solutions:
                break
            options.append(solutions)
        else:
            initial = [v[0] for v in options]
            def compiled(parts):
                return set().union(*(ones for ones,_ in parts)),sinks,[z for _,z in parts]
            yield compiled(initial)
            for i,values in enumerate(options):
                for v in values[1:]:
                    yield compiled(initial[:i]+[v]+initial[i+1:])


def counts_for(data,b,regular,sinks,phases):
    _,_,gaps,model,_,_,_ = data
    m,lo,beta = len(gaps),model['v'],b % 3
    r = [(beta*(i in regular)+sinks.get(i,0)) % 3 for i in range(m)]
    z = frozen_phase_routing.solve_z(model,r,[])
    for h,cycle in zip(phases,model['blocks']):
        for i in cycle:
            z[i] += h
    lam = [(v-u) % 3 for u,v in zip(z,z[1:]+[z[0]+lo])]
    T = [2*int(i in regular) for i in range(m)]
    preceding = {(i-1) % m for i in sinks if i not in regular}
    if any(lam[i] != beta for i in preceding):
        return None
    for initial in range(3):
        eta = [initial]
        for g,l,v in zip(gaps,lam,T):
            eta.append((eta[-1]+g-l-v) % 3)
        assert eta[-1] == initial
        least = []
        upper = []
        for i,g in enumerate(gaps):
            base = max(beta,2*int(eta[i+1]>0))
            least.append(base+(lam[i]-base) % 3)
            cbase = eta[i]+2*int(i in preceding)
            cmin = cbase+(T[i]-cbase) % 3
            upper.append(g+eta[i]-eta[i+1]-cmin)
        if any(x>y for x,y in zip(least,upper)) or not sum(least)<=lo<=sum(upper):
            continue
        extra = lo-sum(least)
        assert extra % 3 == 0
        counts = least.copy()
        for i in range(m):
            add = min(extra,upper[i]-counts[i])
            counts[i] += add
            extra -= add
        run = [g+eta[i]-eta[i+1]-counts[i] for i,g in enumerate(gaps)]
        start = [0]*m
        travels = [counts[i] if i in preceding else beta for i in range(m)]
        if not any(counts[i]-travels[i]+travels[(i+1) % m]*int((i+1) % m in regular)>=3
                   or travels[i]>=3 for i in range(m)):
            allowed = [i for i in range(m) if i not in regular and i not in preceding and counts[i]>=3
                       and counts[i]>=3-beta+2*int(eta[i+1]>0)]
            if not allowed:
                continue
            start[allowed[0]] = 3-beta
        return eta,run,counts,start
    return None


def execute(p,b,data,regular,sinks,supply):
    relative,sites,_,_,_,_,q = data
    eta,run,counts,start = supply
    n,m,beta = len(p),len(sites),b % 3
    lower = set()
    word = []
    for i,site in enumerate(sites):
        after = (i+1) % m
        h = (2-start[after])*int(eta[i+1]>0)
        gap = (sites[after]-site-1) % n
        middle = counts[i]-start[i]-h
        pos = site+1+start[i]+run[i]-eta[i]
        assert middle>=0 and run[i]>=eta[i]
        lower.update((site+j+1) % n for j in range(start[i]))
        lower.update((pos+j) % n for j in range(middle))
        lower.update((site+gap-j) % n for j in range(h))
        for j in range(eta[i+1]):
            word.append((site+gap-h-j) % n+1)
    w = materialize(relative,b,lower)
    ends = {}
    preceding = {(i-1) % m for i in sinks if i not in regular}
    for i,site in enumerate(sites):
        base = site-eta[i]
        span = run[i]+int(i in regular)
        assert span % 3 == 0 and (not start[i] or i not in regular)
        pos = base+1+start[i]+run[i]
        for j in range(counts[i] if i in preceding else beta):
            word.extend(-((pos+j-3*t) % n+1) for t in range(1,span//3+1))
        if i in sinks:
            if i in regular:
                ends[(base+beta+2) % n] = 0
            else:
                ends[base % n] = 2
    c = outgoing_counts(apply_affine(w,word))
    assert sum(c)+3*len(word) == b*(n-b)-q
    assert sum(v % 3 for v in c) == sum(sinks.values())
    packet = next(i for i in range(n) if all(c[(i+j) % n]==0 for j in range(3)))
    word.extend(core_sort(c,ends,packet,ends))
    assert 3*len(word)==b*(n-b)-q+2*sum(sinks.values())
    assert len(word)<=(n*n//4+4)//3 and [v % n for v in w]==p
    return w,word


def mirror(p):
    n = len(p)
    return [-p[-i % n] % n for i in range(n)]


def unmirror(w,word):
    n = len(w)
    source = [-w[0]]+[n-w[n-i] for i in range(1,n)]
    result = []
    for v in word:
        start = (-(abs(v)-1)-3) % n+1
        result.append(-start if v>0 else start)
    return source,result


def six_seed(order,gaps):
    """Find a packet and two left headers on one of the reduced six-site circles."""
    n = 6+sum(gaps)
    for b in range(n):
        if b % 3 != 2 or abs(n-2*b)>3:
            continue
        pp = layout(order,gaps,b)
        data = picture(pp,b)
        cycles = data[3]['blocks']
        for pair in cycles:
            regular = set(range(6))-set(pair)
            for d in pair:
                if (d-1) % 6 in pair:
                    continue
                sinks = {d:1}
                for h,j in product(range(3),repeat=2):
                    supply = counts_for(data,b,regular,sinks,[0,h,j])
                    if supply is not None:
                        return b,regular,sinks,supply
    raise AssertionError(('No six-site base plan',order,gaps))


def six_word(p,b,data):
    _,sites,gaps,model,_,rho,q = data
    n = len(p)
    assert len(sites)==6 and n==2*b and b % 3==2 and rho==1 and q==3
    small = [6+(g-6) % 3 for g in gaps]
    b0,regular,sinks,(eta,run,counts,start) = six_seed(model['tau'],small)
    units = (b-b0)//3
    assert units>=0 and 6+sum(small)-b0<=b
    for i,(g,h) in enumerate(zip(gaps,small)):
        added = (g-h)//3
        lowers = min(units,added)
        counts[i] += 3*lowers
        run[i] += 3*(added-lowers)
        units -= lowers
    assert units==0
    return execute(p,b,data,regular,sinks,(eta,run,counts,start))


def sorting_word(p,b,exhaustive=True):
    """Construct the seven-gap theorem for six or more marks, or try a tighter layout."""
    n = len(p)
    if not 0 < b < n or (b % 3 == (n-b) % 3 == 0) or sum((v-b) % n!=i for i,v in enumerate(p))<6:
        return None
    pictures = [(False,p,b),(True,mirror(p),n-b)]
    plans = []
    for rev,pp,bb in pictures:
        if bb % 3 == 0:
            continue
        data = picture(pp,bb)
        for spec in sink_plans(data,bb):
            if bb*(n-bb)-data[-1]+2*sum(spec.values())<=3*((n*n//4+4)//3):
                plans.append((rev,pp,bb,data,spec))
    if not plans:
        data = picture(p,b)
        if len(data[1])==6 and min(data[2])>=6 and n==2*b and data[-1]==3:
            return six_word(p,b,data)
        return None
    plans.sort(key=lambda x:-x[3][3]['v'])
    for rev,pp,bb,data,spec in plans:
        for regular,sinks,phases in binary_choices(data,spec,bb % 3):
            supply = counts_for(data,bb,regular,sinks,phases)
            if supply is not None:
                w,moves = execute(pp,bb,data,regular,sinks,supply)
                return unmirror(w,moves) if rev else (w,moves)
    rng = Random(8512+sum(i*v for i,v in enumerate(p)))
    for full in ((False,True) if exhaustive else (False,)):
        for rev,pp,bb,data,spec in plans:
            cycles = data[3]['blocks']
            if full:
                choices = all_choices(cycles,data[4],spec,bb % 3)
            else:
                choices = (choice(cycles,data[4],spec,bb % 3,rng) for _ in range(60))
            for regular,sinks,phases in choices:
                supply = counts_for(data,bb,regular,sinks,phases)
                if supply is None:
                    continue
                w,moves = execute(pp,bb,data,regular,sinks,supply)
                return unmirror(w,moves) if rev else (w,moves)
    return None


def verify():
    from fractions import Fraction
    from math import comb
    from verify_small_support_geodesics import deficit

    # Three extra sites in a gap preserve all the local residues.
    for g in (6,7,8):
        for beta,T,lam,e in product((1,2),(0,2),range(3),range(3)):
            f = (e+g-lam-T) % 3
            h = max(beta,2*int(f>0))
            lmin = h+(lam-h) % 3
            cmin = e+(T-e) % 3
            assert lmin+cmin<=g+e-f
    for s in (4,5):
        for r in range(3):
            a = max(h for h in range(s+1) if h % 3==r and 2*h<=s)
            b = min(h for h in range(s+1) if h % 3==r and 2*h>=s)
            mix = Fraction(s-2*a,2*(b-a)) if b!=a else 0
            for j in range(1,s):
                v = [Fraction(0)]*3
                for h,weight in ((a,1-mix),(b,mix)):
                    for take in range(max(0,h-s+j),min(h,j)+1):
                        v[take % 3] += weight*Fraction(comb(j,take)*comb(s-j,h-take),comb(s,h))
                assert max(v)-min(v)<=Fraction(1,2)

    def replay(p,b,w,word):
        n = len(p)
        disp = [v-i for i,v in enumerate(w)]
        assert sum(disp)==0 and max(disp)-min(disp)<=n
        assert [v % n for v in w]==p and apply_affine(w,word)==list(range(n))
        assert len(word)<=(n*n//4+4)//3

    finite = 0
    matchings = [t for t in permutations(range(6))
                 if all(i!=v and t[v]==i for i,v in enumerate(t)) and deficit(t)==3]
    for t in matchings:
        for gaps in chain(product((6,7,8),repeat=6),product((7,8,9),repeat=6)):
            n = 6+sum(gaps)
            if n % 3!=1:
                continue
            b,regular,sinks,supply = six_seed(t,gaps)
            p = layout(t,gaps,b)
            w,word = execute(p,b,picture(p,b),regular,sinks,supply)
            replay(p,b,w,word)
            assert 3*len(word)==b*(n-b)-1
            finite += 1
    assert finite==2430

    rng = Random(332144)
    total = special = double = 0
    residues = [0,0,0]
    for trial in range(1100):
        m = rng.randrange(6,21)
        order = list(range(m))
        while any(i==v for i,v in enumerate(order)):
            rng.shuffle(order)
        if trial % 6 == 0:
            m = rng.randrange(3,9)*2
            order = [j^1 for j in range(m)]
        if trial % 11 == 0:
            m,order = 6,rng.choice(matchings)
        gaps = [rng.randrange(7,12) for _ in range(m)]
        n = m+sum(gaps)
        options = [b for b in range(n) if b % 3 and (n-b) % 3 and abs(n-2*b)<=3]
        if trial % 11 == 0:
            gaps[-1] += (4-n) % 6
            n = m+sum(gaps)
            b = n//2
            special += 1
        else:
            b = rng.choice(options)
        anchor = rng.randrange(n)
        base = layout(order,gaps,b)
        p = [(base[(i-anchor) % n]+anchor) % n for i in range(n)]
        w,word = sorting_word(p,b)
        replay(p,b,w,word)
        length = sum(outgoing_counts(w))
        residues[length % 3] += 1
        double += 3*len(word)-length==8
        total += 1
    print(f"Replayed {finite} six-site bases and {total} target words, including "
          f"{special} grown planar bases. Distance residues {residues}; {double} used excess eight.")
    matching_count = shortest = 0
    rng = Random(930671)
    for pairs in range(3,15):
        m = 2*pairs
        for trial in range(70):
            sites = list(range(m))
            rng.shuffle(sites)
            order = [0]*m
            for u,v in zip(sites[::2],sites[1::2]):
                order[u],order[v] = v,u
            gaps = [6]*m if trial<35 else [rng.randrange(6,9) for _ in sites]
            n = m+sum(gaps)
            for b in range(n):
                if not b % 3 or not (n-b) % 3 or abs(n-2*b)>3:
                    continue
                p = layout(order,gaps,b)
                w,moves = sorting_word(p,b,exhaustive=False)
                replay(p,b,w,moves)
                ell = sum(outgoing_counts(w))
                shortest += len(moves)==ell//3+ell % 3
                matching_count += 1
    print(f"Replayed {matching_count} six-gap chord layouts; {shortest} met the parity lower bound.")


if __name__=='__main__':
    verify()
