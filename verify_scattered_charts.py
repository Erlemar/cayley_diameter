"""Check chart changes, the two-guard preparation, and the explicit diameter estimate."""
from fractions import Fraction
from itertools import permutations
from random import Random

from verify_guarded_charts import chart_depths, defect


def verify_phases():
    rng = Random(23617)
    wrong = charts = 0
    for _ in range(900):
        n = rng.randrange(16, 85)
        middle = list(range(6,n-2))
        rng.shuffle(middle)
        p = list(range(6))+middle+[n-2,n-1]
        positive = [i for i,v in enumerate(p) if v > i]
        negative = [i for i,v in enumerate(p) if v < i]
        ties = [i for i in range(6,n-2) if p[i] == i]
        b = rng.randrange(len(positive),n-len(negative)+1)
        fixed = n-len(positive)-len(negative)
        left = b-len(positive)
        chosen = set(positive)
        if left < 4:
            for i in sorted(positive,key=lambda j: p[j]-j)[:4-left]:
                chosen.remove(i)
        elif fixed-left < 4:
            chosen.update(sorted(negative,key=lambda j: j-p[j])[:4-fixed+left])
        wrong += (set(positive) != chosen)
        outside = sum(abs(p[i]-i) for i in set(positive)^chosen)
        chosen.update(rng.sample(ties,b-4-len(chosen)))
        q = defect(p)
        original = None
        for phase in range(3):
            sites = chosen | set(range(2+phase)) | set(range(n-2,n-phase))
            bands = chart_depths(p,sites,0)
            assert len(sites) == b
            assert sum(r for band in bands for _,_,r in band) <= b*(n-b)-q+2*outside
            cur = [[(c,s,r) for c,s,r in band if 6 <= c < n-2] for band in bands]
            if original is None:
                original = cur
            for j in (0,1):
                shift = phase*(2*j-1)
                assert cur[j] == [(c,s,r+shift) for c,s,r in original[j]]
                assert all(s >= 6 and r >= 2 for _,s,r in cur[j])
            charts += 1
    return charts,wrong


def check_fixed_runs():
    rng = Random(53418)
    credited = 0
    for _ in range(600):
        n = rng.randrange(20,96)
        p = list(range(n))
        samples = rng.sample(range(1,n),rng.randrange(1,n-8))
        targets = samples[:]
        rng.shuffle(targets)
        for i,v in zip(samples,targets):
            p[i] = v
        fixed = [i for i in range(n) if p[i] == i]
        prefix, middle, suffix = fixed[:6], fixed[6:-2], fixed[-2:]
        start = rng.randrange(max(1,len(middle)))
        shifted = middle[start:]+middle[:start]
        central = set(shifted[:rng.randrange(len(middle)+1)])
        positive = {i for i,v in enumerate(p) if v > i}
        for phase in range(3):
            chosen = positive|central|set(prefix[:2+phase])|set(suffix[:2-phase])
            pairs = 0
            for requests in chart_depths(p,chosen,0):
                for (i,a,r),(j,b,s) in zip(requests,requests[1:]):
                    if (prefix[-1] < i and j < suffix[0] and j == i+1
                        and a == i and b == j):
                        assert r == s
                        pairs += 1
            assert pairs >= len(fixed)-(n-len(fixed))-11
            credited += pairs
    return credited


def prep_identity():
    rng = Random(873)
    checked = 0
    for _ in range(800):
        n = rng.randrange(12,100)
        order = list(range(n))
        rng.shuffle(order)
        wanted = rng.sample(order,rng.randrange(1,n-1))
        indices = {v:j for j,v in enumerate(wanted)}
        blanks = [v for v in order if v not in indices]
        indices.update({v:len(wanted)+j for j,v in enumerate(blanks)})
        def area(source):
            p = [indices[v] for v in source]
            return sum(v>w for j,v in enumerate(p) for w in p[j+1:])
        init = area(order)
        for g in (1,2):
            first = blanks[:g]
            cost = sum(order.index(v)-j for j,v in enumerate(first))
            after = first+[v for v in order if v not in first]
            assert area(after) == init+cost
            checked += 1
    return checked


def check_short_arrows():
    # Directly check the two charging arguments on small permutations.
    # For a prescribed cutoff w, retained positive arrows all have length > 2w.
    count = 0
    for p in permutations(range(8)):
        arcs = [(i,v) for i,v in enumerate(p) if i < v]
        z = sum(a<c<b<d for a,b in arcs for c,d in arcs)
        for w in (1,2,3):
            kept = [(i,v) for i,v in arcs if v-i > 2*w]
            starts,ends = {a for a,_ in kept},{b for _,b in kept}
            bins = [set(range(j,min(j+w,8))) for j in range(0,8,w)]
            common = [len(s & starts & ends) for s in bins]
            assert sum(t*(t-1)//2 for t in common) <= z
            assert all(len(a&starts)*len(b&ends) <= z for a,b in zip(bins,bins[1:]))
            assert 8-len(starts|ends) == 8-2*len(kept)+sum(common)
            count += 1
    return count


def radius_bound(n):
    """All costs here are upper allowances for 3d - floor(n^2/4)."""
    top = n*n//4
    uniform = (16*n+204)//9
    bound = (top+4)//3
    for q in range(uniform+1):
        largest = min(2*q,n-1)
        if largest <= 6:
            continue  # arbitrary perturbations of a rotation on at most six sites
        def ordinary(m):
            f = n-m
            regular = uniform-q
            if f >= 4:
                regular = min(regular,(14*n+608+104*m//f)//9-q)
            if f > 8:
                regular = min(regular,(12*n+568+1636*m//f)//9-q,
                              (19*q*f+477*f+918*m)//(3*f),
                              (54*n+2912+8384*m//f)//45-q,
                              (31*q*f+800*f+1550*m)//(5*f),
                              n+(604+1738*m//f-3*max(0,f-m-11))//9-q)
                if 10*m <= 7*f:
                    regular = min(regular,(236*q+5881)//36)
            def at(t,quota):
                # t is the minimum possible |2b-n| in this quota class.
                v = min(uniform,(67*n+1046+13*t)//45)
                if f >= 3:
                    v = min(v,(92*n+2098+20*t)//63+2*(m//f))
                if f >= 2 and quota >= 1:
                    v = min(v,(6*n+192)//5+2*(m//f))
                if f >= 4 and quota >= 2:
                    v = min(v,(8*n+376+84*m//f)//7)
                v -= q+t*t//4
                return min(v,regular) if quota >= 4 else v
            return max(at(n%2,4),*(at(max(n%2,n-2*q-2*j),j) for j in (0,1,3)))

        def paired(m):
            kept = 4*m-6*q
            if kept < 2:
                return 10**9
            omitted = n-kept
            v = (6*n+288)//5+4*(omitted//2)-q
            if kept >= 4:
                v = min(v,(8*n+432)//7+8*omitted-q)
            return v

        # Ordinary allowances increase with m and the chord allowances decrease.
        upper = ordinary(largest)
        if paired(largest) < upper:
            lo, hi = 0, largest
            while hi-lo > 1:
                mid = (lo+hi)//2
                if ordinary(mid) < paired(mid):
                    lo = mid
                else:
                    hi = mid
            upper = max(min(ordinary(m),paired(m)) for m in (lo,hi))
        bound = max(bound,(top+upper)//3)
    return min(bound,(306*top+413*n+16524)//918)


if __name__ == '__main__':
    print('Three-phase charts and cases with reassigned moving labels:',*verify_phases())
    print('Consecutive middle fixed pairs with equal depths:',check_fixed_runs())
    print('Exact inversion counts after preparing one or two blanks:',prep_identity())
    print('Short-arrow crossing and overlap checks:',check_short_arrows())
    largest = max((Fraction(270*radius_bound(n)-90*(n*n//4)-89*n,270),n) for n in range(12,1000))
    assert largest == (Fraction(1831,90),273)
    assert radius_bound(100) == 884 and radius_bound(1000) == 83670
    print('Maximum finite intercept and its size:',*largest)
    print('Upper bounds at 100 and 1000 sites:',radius_bound(100),radius_bound(1000))
