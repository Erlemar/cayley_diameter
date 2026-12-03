"""Forest routing with local transfers that dispose of surplus upper labels on the right."""

from itertools import permutations, product
from random import Random

from dataset.codex.full_goal.binary_front import frozen_phase_routing, frozen_weighted_routing
from wrapped4_bridge import apply_affine
from wrapped4_general import inverse_lift, outgoing_counts, target
from wrapped4_residue_lifts import materialize, relative_data
from wrapped4_sparse_cores import core_sort


def forest(p, b, cut, prescribed=None, edge_limit=None):
    relative, sites, compact, lower = relative_data(p,b)
    s = len(sites)
    t = sum(x-i for i,x in enumerate(compact))//s
    intrinsic = outgoing_counts(compact)
    ordinal = [v % s for v in compact]
    cycles = []
    owner = [-1]*s
    weights = {}
    defect = 0
    for i in range(s):
        if owner[i] != -1:
            continue
        group = []
        j = i
        while owner[j] == -1:
            group.append(j)
            owner[j] = len(cycles)
            j = ordinal[j]
        u = sum(compact[j]-j for j in group)//s
        charge = (s-t)*u-sum(intrinsic[j] for j in group)
        weights[len(cycles)] = charge
        defect += charge
        cycles.append(group)
    model = dict(m=s,tau=ordinal,v=lower,blocks=cycles,
                 constants=[h+(v//s)*lower for h,v in zip(intrinsic,compact)])
    if prescribed is None:
        terminals = {c for c,w in weights.items() if w==1}
        chosen = frozen_weighted_routing.budget_plan(owner,terminals,start=cut,weights=weights)
        assert frozen_weighted_routing.check_plan(owner,chosen,terminals,weights) <= 1
        usual_limit = 3*len(cycles)//4
        limit = usual_limit if edge_limit is None else min(edge_limit,usual_limit)
        chosen = chosen[:limit]
        residues, sinks = frozen_phase_routing.plan_residues(model,chosen)
    else:
        chosen,sinks = prescribed
        residues = [sinks.get(i,0) for i in range(s)]
        for i,r in chosen.items():
            residues[i] = r
            residues[(i+1) % s] = 3-r
    if prescribed is None and edge_limit is None:
        assert 2*sum(sinks.values()) <= defect+3
    else:
        n = len(p)
        assert b*(n-b)-defect+2*sum(sinks.values()) <= 3*((n*n//4+4)//3)
    phase = frozen_phase_routing.solve_z(model,residues,chosen)
    lam = [(y-x) % 3 for x,y in zip(phase,phase[1:]+[lower])]
    active = {i:residues[i] for i in chosen if residues[i]}
    assert all(lam[i]==r for i,r in active.items())
    parent = list(range(len(cycles)))
    def root(j):
        while parent[j] != j:
            j = parent[j]
        return j
    for i in active:
        parent[root(owner[i])] = root(owner[(i+1) % s])
    colors = [root(j) for j in owner]
    gaps = [(sites[(i+1) % s]-v-1) % len(p) for i,v in enumerate(sites)]
    lam = choose_phases(gaps,lam,colors,active,sinks)
    return relative,sites,lower,defect,active,sinks,lam


def choose_phases(gaps, lam, colors, flow, sinks, minimize_lower=False):
    """Fix free component phases successively to bound the selected quota."""
    m = len(gaps)
    terms = []
    for i in range(m):
        if minimize_lower:
            j = (i+1) % m
            if colors[i] != colors[j]:
                terms.append((colors[j],colors[i],lam[i]))
            continue
        if i in sinks or i in flow:
            continue
        j = i
        residue = gaps[j]-lam[j]
        j = (j+1) % m
        while j in sinks:
            residue += gaps[j]-lam[j]-2
            j = (j+1) % m
        if colors[i] != colors[j]:
            terms.append((colors[i],colors[j],residue))
    shift = {}
    for color in dict.fromkeys(colors):
        incident = [(a,b,r) for a,b,r in terms if (a==color and b in shift)
                    or (b==color and a in shift)]
        def score(v):
            return sum((r+shift.get(a,v)-shift.get(b,v)) % 3 for a,b,r in incident)
        shift[color] = min(range(3),key=score)
    return [(r-shift[colors[i]]+shift[colors[(i+1) % m]]) % 3
            for i,r in enumerate(lam)]


def transfer_word(site, gap, count, residue, n):
    """Send surplus uppers right and then move the two groups of lowers left."""
    upper = gap-count
    spare = (upper-2) % 3
    corridor = upper-spare
    assert corridor >= 2 and (corridor+1) % 3 == 0 and count % 3 == residue
    end = site+gap+1
    demand = 3-residue
    inside = 2-demand if spare else 0
    moves = [(end-inside-j-1) % n + 1 for j in range(spare)]
    trips = (corridor+1)//3
    for j in range(count):
        pos = site+corridor+1+j
        moves.extend(-((pos-3*t) % n + 1) for t in range(1,trips+1))
    for j in range(demand):
        moves.extend(-((end-spare+1+j-3*t) % n + 1) for t in range(1,trips+1))
    return moves


def sink_headers(gaps, lam, sinks):
    """Choose the carrier position in each triple by propagating upper residues."""
    m = len(gaps)
    headers = [[0,0] for _ in gaps]
    offsets = {}
    for first in sinks:
        if (first-1) % m in sinks:
            continue
        j = first
        before = (gaps[j-1]-lam[j-1]) % 3
        while j in sinks:
            offsets[j] = before
            headers[(j-1) % m][1] = before
            headers[j][0] = 2-before
            before = (gaps[j]-lam[j]-(2-before)) % 3
            j = (j+1) % m
    assert len(offsets) == len(sinks)
    return headers, offsets


def oriented_word(p, b, plan):
    n = len(p)
    relative,sites,total,q,flow,sinks,lam = plan
    s = len(sites)
    gaps = [(sites[(i+1) % s]-v-1) % n for i,v in enumerate(sites)]
    headers,offsets = sink_headers(gaps,lam,sinks)
    minimum, maximum = [], []
    for i,(g,r) in enumerate(zip(gaps,lam)):
        if i in flow:
            lo, upper = 0, 2
        else:
            previous = (i-1) % s
            lo = 3-flow[previous] if previous in flow else 0
            upper = sum(headers[i])
        low = lo+(r-lo) % 3
        hi = g-upper-(g-upper-r) % 3
        if low > hi:
            return None
        minimum.append(low)
        maximum.append(hi)
    spare = total-sum(minimum)
    if not 0 <= spare <= sum(maximum)-sum(minimum):
        return None
    assert spare % 3 == 0
    counts = minimum.copy()
    for i in range(s):
        take = min(spare, maximum[i]-counts[i])
        counts[i] += take
        spare -= take
    lower = set()
    for i,(site,g,count) in enumerate(zip(sites,gaps,counts)):
        skip = headers[i][0]
        inside = 0
        if i in flow:
            upper = g-count
            surplus = (upper-2) % 3
            skip = upper-surplus
            inside = flow[i]-1 if surplus else 0
        lower.update((site+skip+1+j) % n for j in range(count-inside))
        lower.update((site+g-j) % n for j in range(inside))
    w = materialize(relative,b,lower)
    prefix = []
    for i,r in flow.items():
        prefix.extend(transfer_word(sites[i],gaps[i],counts[i],r,n))
    state = apply_affine(w,prefix)
    c = outgoing_counts(state)
    assert sum(c)+3*len(prefix) == b*(n-b)-q
    # A path end of residue zero may have reserved two headers when fitting
    # the quotas. Its three compatible rows can now be swept independently.
    sinks = {i:r for i,r in sinks.items() if r}
    carriers = {sites[i]:r for i,r in sinks.items()}
    ends = {(sites[i]+2-offsets[i]) % n:offsets[i] for i in sinks}
    assert all(c[i] % 3 == sinks.get(j,0) for j,i in enumerate(sites)
               if j in sinks)
    assert all(c[i] % 3 == 0 for i in range(n) if i not in carriers)
    protected = {(e-j) % n for e in ends for j in range(3)}
    assert all(c[i] == b for i in protected if i not in carriers)
    packet = next((i for i in range(n) if all(c[(i+j) % n] == 0
                  and (i+j) % n not in protected for j in range(3))),None)
    if packet is None:
        return None
    word = prefix+core_sort(c,ends,packet,ends)
    assert 3*len(word) == b*(n-b)-q+2*sum(sinks.values())
    assert len(word) <= (n*n//4+4)//3
    return w,word,len(flow),len(sinks)


def reversed_plan(p,b,plan):
    """Mirror the same forest for H p^{-1} H, with H(i)=b-i."""
    relative,sites,_,_,flow,sinks,_ = plan
    n,s = len(p),len(sites)
    inverse = [0]*n
    for i,v in enumerate(relative):
        inverse[v] = i
    mirrored = [(b-inverse[-i % n]) % n for i in range(n)]
    index = {site:i for i,site in enumerate(sorted(-v % n for v in sites))}
    reflected = [index[-v % n] for v in sites]
    edges = {reflected[(i+1) % s]:3-r for i,r in flow.items()}
    tails = {reflected[i]:r for i,r in sinks.items()}
    return mirrored,forest(mirrored,b,0,(edges,tails))


def sorting_word(p, b, cut=0, reverse_first=False, edge_limit=None):
    """Return a minimum source and its sorting word, trying both orientations."""
    n = len(p)
    if not 0 <= b < n or b % 3:
        return None
    if all((v-b) % n==i for i,v in enumerate(p)):
        w = materialize(list(range(n)),b,set(range(b)))
        word = [start+j+1 for j in range(0,b,3) for start in range(n-b-1,-1,-1)]
        # The lower sites precede the uppers; use their translated periodic copy.
        word = [(m+b) % n or n for m in word]
        return w,word,0,0
    plan = forest(p,b,cut,edge_limit=edge_limit)
    for reverse in (reverse_first,not reverse_first):
        if not reverse:
            result = oriented_word(p,b,plan)
            if result is not None:
                return result
            continue
        mirrored,other = reversed_plan(p,b,plan)
        result = oriented_word(mirrored,b,other)
        if result is not None:
            w,word,edges,sinks = result
            inv = inverse_lift(w)
            source = [b-target(inv,b-i) for i in range(n)]
            letters = []
            for m in reversed(word):
                start = (b-(abs(m)-1)-3) % n+1
                letters.append(start if m>0 else -start)
            return source,letters,edges,sinks
    return None


def layout(order, gaps, b):
    n = len(order)+sum(gaps)
    sites = [0]
    for g in gaps[:-1]:
        sites.append(sites[-1]+g+1)
    p = [(i+b) % n for i in range(n)]
    for i,v in enumerate(order):
        p[sites[i]] = (sites[v]+b) % n
    return p


def verify():
    count = active = mixed = four = five = reverse = 0

    def check(order,gaps,b,cut):
        nonlocal count,active,mixed,four,five,reverse
        p = layout(order,gaps,b)
        backwards = count % 2 == 1
        ans = sorting_word(p,b,cut,reverse_first=backwards)
        assert ans is not None, (order,gaps,b,cut)
        w,word,edges,sinks = ans
        assert [x % len(p) for x in w] == p and apply_affine(w,word)==list(range(len(p)))
        disp = [v-i for i,v in enumerate(w)]
        assert sum(disp)==0 and max(disp)-min(disp)<=len(p)
        count += 1
        active += edges>0
        mixed += sinks>0
        four += min(gaps)==4
        five += min(gaps)==5
        reverse += backwards

    for s in (2,3,4):
        for order in permutations(range(s)):
            if any(i==v for i,v in enumerate(order)):
                continue
            for gaps in product(range(4,8),repeat=s):
                n = s+sum(gaps)
                for b in range(0,n,3):
                    if min(b,n-b)>=3*s:
                        check(order,gaps,b,0)
    rng = Random(53877)
    for _ in range(900):
        s = rng.randrange(4,19)
        order = list(range(s))
        while any(i==v for i,v in enumerate(order)):
            rng.shuffle(order)
        gaps = [rng.randrange(4,10) for _ in range(s)]
        while sum(gaps) < 5*s:
            gaps[rng.randrange(s)] += 1
        n = s+sum(gaps)
        choices = range(3*s,n-3*s+1,3)
        check(order,gaps,rng.choice(choices),rng.randrange(s))
    for n in range(9,42):
        for b in range(0,n,3):
            p = [(i+b) % n for i in range(n)]
            w,word,_,_ = sorting_word(p,b)
            assert apply_affine(w,word)==list(range(n)) and len(word)==b*(n-b)//3
    print(f"Replayed {count} full words; {active} used active forest transfers, "
          f"{mixed} used exceptional cores, {four} had minimum gap four, "
          f"{five} had minimum gap five; {reverse} requested the mirrored plan first.")


if __name__ == "__main__":
    verify()
